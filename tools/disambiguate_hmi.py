#!/usr/bin/env python
"""Align me_invert.py scans to HMI and resolve the 180-degree azimuth
ambiguity against the HMI SHARP vector field, for every scan (cluster job;
needs numpy, scipy, astropy only).

HMI input: hmi_<YYYYmmdd_HHMMSS>.npz from prep_hmi.py (run where sunpy is),
one per 12-min record, already north up on a helioprojective grid with the
SHARP CEA Br/Bt/Bp sampled on it.

Per scan
1. alignment: SST I_wing (far wing), resampled to the HMI plate scale, is
   located on the nearest HMI continuum by masked normalised cross-
   correlation (auto_align.find_sst_offset from SST_HMI_alignment_tool),
   searched within +-60" of the header pointing, plate scale +-4 %,
   rotation +-3 deg. If that correlation is < 0.5 (seeing), |B_los| is
   aligned on |HMI magnetogram| instead and the better one kept.
   Check written per scan: correlation and slope of SST B_los (blurred to
   1") against the HMI magnetogram.
2. per-pixel local frame from the aligned helioprojective position.
3. HMI reference field turned into the image frame; each pixel takes the
   SST transverse direction (azi or azi+180) closer to HMI's where HMI's
   image-plane transverse field >= --min-hmi-bt, elsewhere the potential-
   field choice refined by local smoothing (disambiguate_me.py's scheme).
4. local field B_z (up), B_w (west), B_n (north) of the chosen solution,
   B_z of the other one, and classes of opposite-polarity pixels.

Output per scan in OUT/<series>/:
  dis_scanNNNN.fits  primary header: alignment, HMI record, full-frame WCS
                     (helioprojective, HMI observer); extension DISAMB:
                     int16 cube on the me_scan pixel grid, planes
                     Bz, Bw, Bn, Bz_other [G], FLAGS = class + 8*flip + 16*hmi
                     (class 1 robust opposite, 3 opposite only for one
                     azimuth, 4 spot polarity, 0 no data; flip: disambiguated
                     azimuth = azi_deg + 180; hmi: HMI decided the pixel)
  mov_scanNNNN.npz   4x binned I_wing, Blos, Bz, class + spot centre,
                     disc-centre direction and the 12-sector table, for
                     movies and time series
and OUT/<series>/align_<task>.csv with one line per scan.

    python disambiguate_hmi.py --hmi-prep DIR --out DIR folder[:scan,scan,..] ...
    python disambiguate_hmi.py --hmi-prep DIR --out DIR --list tasks.txt --task N
(tasks.txt: one "folder scan,scan,..." per line; --task picks a line, 0-based)
"""
import argparse
import glob
import os
import sys
import time
from datetime import datetime

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates, uniform_filter, zoom, label, gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.expanduser("~/Desktop/SST_HMI_alignment_tool"))
try:
    from sst_hmi_align.auto_align import find_sst_offset, rotate_image   # noqa: E402
except ImportError:                                                       # copied next to this script
    from auto_align import find_sst_offset, rotate_image                  # noqa: E402
from disambiguate_me import potential_local                               # noqa: E402

ME = dict(Blos=11, Btrans=12, azi_deg=14, I_wing=10, vlos=3)
OUTPLANES = ["Bz", "Bw", "Bn", "Bz_other", "FLAGS"]


# ---------------------------------------------------------------- inputs
def read_me(path):
    if path.endswith(".npz"):           # key frames extracted for local tests
        z = np.load(path)
        hd = fits.Header()
        for k, v in z["meta"]:
            if v != "None":
                try:
                    hd[k] = float(v) if k in ("MU", "XCEN", "YCEN", "PIXSCALE", "VQS", "SCAN") else v
                except ValueError:
                    hd[k] = v
        return {k: z[k].astype(np.float64) for k in ME}, hd
    with fits.open(path, memmap=True) as h:
        hd = h[0].header.copy()
        d = {k: np.array(h[0].data[p], dtype=np.float64) for k, p in ME.items()}
    return d, hd


class HMI:
    def __init__(self, folder):
        self.files = sorted(glob.glob(os.path.join(folder, "hmi_*.npz")))
        self.times = [datetime.strptime(os.path.basename(f)[4:19], "%Y%m%d_%H%M%S") for f in self.files]
        self.cache = {}

    def nearest(self, t):
        k = int(np.argmin([abs((x - t).total_seconds()) for x in self.times]))
        f = self.files[k]
        if f not in self.cache:
            self.cache = {f: dict(np.load(f))}
        return self.cache[f], self.times[k]


# ---------------------------------------------------------------- alignment
def _search(img, ref, pix, sc, scales, rots, centre, margin):
    """find_sst_offset on a crop of ref around centre (grid px)"""
    hx = (img.shape[1] * pix / 2 + margin) / sc
    hy = (img.shape[0] * pix / 2 + margin) / sc
    ox, oy = max(0, int(centre[0] - hx)), max(0, int(centre[1] - hy))
    data = ref[oy:int(centre[1] + hy), ox:int(centre[0] + hx)]
    best = None
    for f in scales:
        r = find_sst_offset(data, img, pix * f / sc, rotation=None)
        if best is None or r.score > best[0].score:
            best = (r, f)
    f0 = best[1]
    for ang in rots:
        if ang:
            r = find_sst_offset(data, img, pix * f0 / sc, rotation=float(ang))
            if r.score > best[0].score:
                best = (r, f0)
    best[0].x_pix += ox
    best[0].y_pix += oy
    return best


def rot_affine(shape, ang):
    """affine map SST pixel (u, v) -> pixel of rotate_image(img, ang),
    measured by rotating the coordinate images themselves (exact for the
    linear interpolation used), so no sign convention has to be assumed"""
    if not ang:
        return np.eye(2), np.zeros(2)
    ny, nx = shape
    v, u = np.mgrid[0:ny, 0:nx].astype(float)
    ru, rv = rotate_image(u, ang), rotate_image(v, ang)
    jj, ii = np.nonzero(np.isfinite(ru) & np.isfinite(rv))
    k = np.random.default_rng(0).choice(len(ii), min(len(ii), 20000), replace=False)
    src = np.stack([ru[jj[k], ii[k]], rv[jj[k], ii[k]], np.ones(len(k))], 1)
    A, *_ = np.linalg.lstsq(src, np.stack([ii[k], jj[k]], 1).astype(float), rcond=None)
    M, b = A[:2].T, A[2]
    return M, b


def sst_to_grid(u, v, res, sf, M, b):
    ur = M[0, 0] * u + M[0, 1] * v + b[0]
    vr = M[1, 0] * u + M[1, 1] * v + b[1]
    return res.x_pix + (ur + 0.5) * sf - 0.5, res.y_pix + (vr + 0.5) * sf - 0.5


# ---------------------------------------------------------------- geometry
def geometry(tx, ty, b0, rsun):
    x, y = tx / rsun, ty / rsun
    z = np.sqrt(np.clip(1 - x * x - y * y, 0, None))
    r = np.stack([x, y, z])
    pole = np.array([0.0, np.cos(np.radians(b0)), np.sin(np.radians(b0))])[:, None, None]
    ew = np.cross(pole, r, axis=0)
    ew /= np.linalg.norm(ew, axis=0)
    en = np.cross(r, ew, axis=0)
    return ew, en, r


def find_spot(I):
    b = 8
    ny, nx = (I.shape[0] // b) * b, (I.shape[1] // b) * b
    s = np.nan_to_num(I[:ny, :nx], nan=1.0).reshape(ny // b, b, nx // b, b).mean((1, 3))
    lab, n = label(uniform_filter(s, 3) < 0.6)
    k = 1 + int(np.argmax(np.bincount(lab.ravel())[1:]))
    jj, ii = np.nonzero(lab == k)
    return ii.mean() * b + b / 2, jj.mean() * b + b / 2


# ---------------------------------------------------------------- one scan
def process(path, hmi, args, outdir, csv):
    t0 = time.time()
    scan = int(os.path.basename(path).split("scan")[1][:4])
    out = os.path.join(outdir, f"dis_scan{scan:04d}.fits")
    if os.path.exists(out) and not args.overwrite:
        print("exists", out, flush=True)
        return
    d, hdr = read_me(path)
    t = datetime.fromisoformat(hdr["DATE-OBS"][:26])
    pix = float(hdr["PIXSCALE"])
    ny, nx = d["Blos"].shape
    H, th = hmi.nearest(t)
    sc = float(H["scale"])
    dt = (t - th).total_seconds() / 60
    gy, gx = H["Tx"].shape
    # header pointing -> grid pixel (grid is north up: Tx ~ column, Ty ~ row)
    txrow, tycol = H["Tx"][gy // 2], H["Ty"][:, gx // 2]
    centre = (np.interp(float(hdr["XCEN"]), txrow, np.arange(gx)),
              np.interp(float(hdr["YCEN"]), tycol, np.arange(gy)))

    # 1. alignment
    I = d["I_wing"].copy()
    I[~np.isfinite(I) | (I <= 0)] = np.nan
    scales = np.arange(0.96, 1.041, 0.01) if args.scale is None else [args.scale]
    rots = (-3, -1.5, 1.5, 3) if args.rot else ()
    res, f = _search(I, H["cont"], pix, sc, scales, rots, centre, args.margin)
    on = "continuum"
    if res.score < 0.5:
        r2, f2 = _search(np.abs(d["Blos"]), np.abs(np.nan_to_num(H["mag"])), pix, sc,
                         scales, (), centre, args.margin)
        if r2.score > res.score:
            res, f, on = r2, f2, "|B_los|"
    sf = pix * f / sc
    M, b = rot_affine((ny, nx), res.rotation)
    # full-resolution grid coordinates (bilinear from a coarse mesh: the map is affine)
    step = 16
    gu, gv = np.meshgrid(np.arange(0, nx + step, step, dtype=float), np.arange(0, ny + step, step, dtype=float))
    Xg, Yg = sst_to_grid(gu, gv, res, sf, M, b)
    idx = np.meshgrid(np.arange(ny) / step, np.arange(nx) / step, indexing="ij")
    X = map_coordinates(Xg, idx, order=1, mode="nearest")
    Y = map_coordinates(Yg, idx, order=1, mode="nearest")
    del idx
    samp = lambda a, **k: map_coordinates(np.asarray(a, float), [Y, X], order=1, mode="constant",
                                          cval=np.nan, **k)
    Tx, Ty = samp(H["Tx"]), samp(H["Ty"])
    hBr, hBt, hBp = samp(H["Br"]), samp(H["Bt"]), samp(H["Bp"])

    # check against the HMI magnetogram (2 % random sample)
    blos = d["Blos"]
    bl1 = gaussian_filter(np.nan_to_num(blos), 0.45 / pix)
    rng = np.random.default_rng(scan)
    pick = rng.random(blos.shape) < 0.02
    mh = map_coordinates(np.nan_to_num(H["mag"]), [Y[pick], X[pick]], order=1, cval=np.nan)
    ok = np.isfinite(blos[pick]) & (np.abs(mh) > 100)
    cc = np.corrcoef(bl1[pick][ok], mh[ok])[0, 1] if ok.sum() > 50 else np.nan
    slope = np.polyfit(mh[ok], bl1[pick][ok], 1)[0] if ok.sum() > 50 else np.nan
    del bl1

    # 2. geometry
    ew, en, r = geometry(Tx, Ty, float(H["b0"]), float(H["rsun"]))
    mu = r[2]

    # 3. two solutions and the choice
    btr = d["Btrans"]
    azi = np.radians(d["azi_deg"])
    good = np.isfinite(blos) & np.isfinite(btr) & np.isfinite(azi) & np.isfinite(Tx)
    bx, by = -btr * np.sin(azi), btr * np.cos(azi)
    w1 = bx * ew[0] + by * ew[1] + blos * ew[2]
    n1 = bx * en[0] + by * en[1] + blos * en[2]
    z1 = bx * r[0] + by * r[1] + blos * r[2]
    w2 = -bx * ew[0] - by * ew[1] + blos * ew[2]
    n2 = -bx * en[0] - by * en[1] + blos * en[2]
    z2 = -bx * r[0] - by * r[1] + blos * r[2]
    hx = hBp * ew[0] - hBt * en[0] + hBr * r[0]
    hy = hBp * ew[1] - hBt * en[1] + hBr * r[1]
    use_h = np.isfinite(hx) & (np.hypot(hx, hy) >= args.min_hmi_bt)
    flip_h = (bx * hx + by * hy) < 0
    del hx, hy

    bb = 4
    nyb, nxb = ny // bb * bb, nx // bb * bb
    bzb = np.nan_to_num(blos / np.maximum(mu, 0.2))[:nyb, :nxb].reshape(nyb // bb, bb, nxb // bb, bb).mean((1, 3))
    pw, pn = potential_local(bzb, pix * bb, float(H["rsun"]))
    pad = lambda a: np.pad(zoom(a, bb, order=1), ((0, ny - nyb), (0, nx - nxb)), mode="edge")
    pw, pn, pz = pad(pw), pad(pn), pad(bzb)
    px = pw * ew[0] + pn * en[0] + pz * r[0]
    py = pw * ew[1] + pn * en[1] + pz * r[1]
    flip_p = (bx * px + by * py) < 0
    del pw, pn, pz, px, py
    flip = np.where(use_h, flip_h, flip_p)
    strong = good & (btr > args.min_bt)
    m = strong.astype(float)
    for _ in range(15):
        W, N, Z = np.where(flip, w2, w1), np.where(flip, n2, n1), np.where(flip, z2, z1)
        mw, mn, mz = (uniform_filter(np.nan_to_num(a) * m, 9) for a in (W, N, Z))
        new = np.where(strong & ~use_h, (w2 * mw + n2 * mn + z2 * mz) > (w1 * mw + n1 * mn + z1 * mz), flip)
        changed = (new != flip).sum()
        flip = new
        if changed < 0.0002 * strong.sum():
            break
    del W, N, Z, mw, mn, mz
    Bw, Bn = np.where(flip, w2, w1), np.where(flip, n2, n1)
    Bz, Bzo = np.where(flip, z2, z1), np.where(flip, z1, z2)

    # 4. classes and sectors
    cx, cy = find_spot(d["I_wing"])
    rr = np.hypot(np.arange(nx)[None, :] - cx, np.arange(ny)[:, None] - cy) * pix
    um = good & (rr < 5) & (d["I_wing"] < 0.6)
    pol = 1.0 if np.nanmedian(blos[um]) > 0 else -1.0
    opp = good & (pol * blos < -args.opp)
    cls = np.zeros((ny, nx), np.int16)
    cls[good & ~opp] = 4
    cls[opp & (pol * z1 < 0) & (pol * z2 < 0)] = 1
    cls[opp & (cls != 1)] = 3
    sel = strong & use_h & (rr < 30)
    agree = float(np.mean(flip_p[sel] == flip_h[sel])) if sel.any() else np.nan
    hfrac = float(np.mean(use_h[strong & (rr < 30)])) if (strong & (rr < 30)).any() else np.nan

    icx, icy = int(cx), int(cy)
    tx_s, ty_s = float(Tx[icy, icx]), float(Ty[icy, icx])
    phi_dc = np.arctan2(-ty_s, -tx_s)
    thp = (np.arctan2(Ty - ty_s, Tx - tx_s) - phi_dc + np.pi / 12) % (2 * np.pi)
    sect = np.minimum((thp / (np.pi / 6)).astype(int), 11)
    ring = good & (rr > 5) & (rr < 16)
    rows = {}
    for key, s_ in (("opp_blos", opp), ("robust", cls == 1), ("depends", cls == 3),
                    ("opp_bz", pol * Bz < -args.opp), ("hmi_opp_br", pol * hBr < -50)):
        rows[key] = np.array([100 * (s_ & ring & (sect == k)).sum() / max((ring & (sect == k)).sum(), 1)
                              for k in range(12)], np.float32)

    # ---- write
    flags = cls + 8 * flip.astype(np.int16) + 16 * use_h.astype(np.int16)
    cube = np.stack([np.clip(np.round(np.nan_to_num(a)), -32000, 32000).astype(np.int16)
                     for a in (Bz, Bw, Bn, Bzo)] + [flags.astype(np.int16)])
    cube[:4, ~good] = -32768
    ph = fits.Header()
    for k in ("DATE-OBS", "SCAN", "CUBE", "MU", "XCEN", "YCEN", "PIXSCALE"):
        if k in hdr:
            ph[k] = hdr[k]
    ph["ME_FILE"] = os.path.basename(path)
    ph["CTYPE1"], ph["CTYPE2"] = "HPLN-TAN", "HPLT-TAN"
    ph["CUNIT1"] = ph["CUNIT2"] = "arcsec"
    jc, ic = ny // 2, nx // 2
    ph["CRPIX1"], ph["CRPIX2"] = ic + 1, jc + 1
    ph["CRVAL1"], ph["CRVAL2"] = float(Tx[jc, ic]), float(Ty[jc, ic])
    # local Jacobian of (Tx, Ty) w.r.t. pixel -> CD matrix (includes scale and rotation)
    ph["CD1_1"] = float(Tx[jc, ic + 1] - Tx[jc, ic]); ph["CD1_2"] = float(Tx[jc + 1, ic] - Tx[jc, ic])
    ph["CD2_1"] = float(Ty[jc, ic + 1] - Ty[jc, ic]); ph["CD2_2"] = float(Ty[jc + 1, ic] - Ty[jc, ic])
    ph["HGLT_OBS"] = (float(H["b0"]), "HMI observer latitude [deg]")
    ph["RSUN_OBS"] = (float(H["rsun"]), "[arcsec] at HMI")
    ph["HMIREC"] = str(H["record"])
    ph["HMIDT"] = (round(dt, 2), "SST - HMI time [min]")
    ph["ALIGNON"] = on
    ph["ALIGNR"] = (round(float(res.score), 4), "alignment correlation")
    ph["ALIGNSC"] = (round(float(f), 3), "plate scale factor")
    ph["ALIGNROT"] = (float(res.rotation), "image rotation found [deg]")
    ph["MAGCORR"] = (round(float(cc), 3), "SST B_los (1\") vs HMI magnetogram")
    ph["MAGSLOPE"] = (round(float(slope), 3), "SST/HMI B_los")
    ph["POL"] = pol
    ph["HMIFRAC"] = (round(hfrac, 3), "strong px decided by HMI (r<30\")")
    ph["POTAGREE"] = (round(agree, 3), "potential choice agrees with HMI")
    ph["MINHMIBT"] = args.min_hmi_bt
    for i, p in enumerate(OUTPLANES):
        ph[f"PAR{i:02d}"] = p
    ph["FLAGS"] = "class + 8*flip + 16*hmi; class 1 robust opp, 3 azimuth-dependent, 4 spot pol"
    eh = fits.Header()
    eh["BLANK"] = -32768
    eh["BUNIT"] = "G"
    hdus = fits.HDUList([fits.PrimaryHDU(header=ph),
                         fits.CompImageHDU(cube, header=eh, name="DISAMB", compression_type="RICE_1")])
    tmp = out + ".tmp"
    hdus.writeto(tmp, overwrite=True)
    os.replace(tmp, out)

    bin4 = lambda a: np.nanmean(a[:nyb, :nxb].reshape(nyb // 4, 4, nxb // 4, 4), axis=(1, 3)).astype(np.float16)
    np.savez_compressed(os.path.join(outdir, f"mov_scan{scan:04d}.npz"),
                        I_wing=bin4(d["I_wing"]), Blos=bin4(np.where(good, blos, np.nan)),
                        Bz=bin4(np.where(good, Bz, np.nan)), cls=cls[:nyb:4, :nxb:4].astype(np.int8),
                        spot=np.array([cx, cy, tx_s, ty_s]), phi_dc=phi_dc, pol=pol,
                        date=hdr["DATE-OBS"], pix=pix * 4, **{f"sect_{k}": v for k, v in rows.items()})
    line = (f"{os.path.basename(os.path.dirname(path))},{scan},{hdr['DATE-OBS'][:19]},{H['record']},{dt:.1f},"
            f"{on},{res.score:.3f},{f:.2f},{res.rotation:.1f},{tx_s - (float(hdr['XCEN']) + (cx - (nx - 1) / 2) * pix):.2f},"
            f"{ty_s - (float(hdr['YCEN']) + (cy - (ny - 1) / 2) * pix):.2f},{cc:.3f},{slope:.3f},{hfrac:.3f},{agree:.3f},"
            f"{time.time() - t0:.0f}")
    csv.write(line + "\n")
    csv.flush()
    print(line, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("specs", nargs="*", help="me folder[:scan,scan,...]")
    ap.add_argument("--list", help="task list: 'folder scan,scan,...' per line")
    ap.add_argument("--task", type=int, help="line of --list (0-based); default $SLURM_ARRAY_TASK_ID")
    ap.add_argument("--hmi-prep", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-hmi-bt", type=float, default=150.0)
    ap.add_argument("--min-bt", type=float, default=200.0)
    ap.add_argument("--opp", type=float, default=150.0)
    ap.add_argument("--margin", type=float, default=60.0, help="alignment search radius around the header pointing [arcsec]")
    ap.add_argument("--scale", type=float, help="fix the plate scale factor (default: search 0.96-1.04)")
    ap.add_argument("--no-rot", dest="rot", action="store_false", help="skip the rotation search")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    specs = list(a.specs)
    task = a.task if a.task is not None else int(os.environ.get("SLURM_ARRAY_TASK_ID", -1))
    if a.list:
        lines = [l.split() for l in open(a.list) if l.strip() and not l.startswith("#")]
        specs = [f"{lines[task][0]}:{lines[task][1]}"]
    hmi = HMI(a.hmi_prep)
    for spec in specs:
        folder, _, scans = spec.partition(":")
        folder = folder.rstrip("/")
        if folder.endswith(".npz"):
            files, folder = [folder], folder.rsplit("_scan", 1)[0]
        else:
            files = ([os.path.join(folder, f"me_scan{int(s):04d}.fits") for s in scans.split(",")] if scans
                     else sorted(glob.glob(os.path.join(folder, "me_scan*.fits"))))
        outdir = os.path.join(a.out, os.path.basename(folder))
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir, f"align_{max(task, 0):03d}.csv"), "a") as csv:
            for f in files:
                try:
                    process(f, hmi, a, outdir, csv)
                except Exception as e:      # one bad scan must not stop the task
                    print("FAILED", f, repr(e), flush=True)


if __name__ == "__main__":
    main()
