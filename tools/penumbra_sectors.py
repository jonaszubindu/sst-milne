#!/usr/bin/env python
"""Radial profiles in azimuthal sectors around a sunspot, for every scan.

For each me_scanNNNN.fits of the given me_invert output folders the spot
(largest dark structure, followed from scan to scan) is located and
medians of intensity, field and velocity are taken in bins of radius
(0.25 arcsec) and azimuth (12 sectors of 30 deg) around the umbra centroid.
Sector 0 is centred on the direction to disc centre, sector 6 on the
direction to the limb, counted counter-clockwise in the image (the SSTRED
WCS has HPLN along +x and HPLT along +y).

Local-frame inclination: the azimuth reference of the Stokes frame is not
assumed; per scan the offset (and sense) is fitted so that the transverse
field is radial on average around the spot (header-like outputs AZOFF,
AZALIGN), the 180-deg ambiguity is resolved towards the radial direction
(outward for positive, inward for negative polarity) and the field is
projected on the local vertical at the spot. inc_loc = 0: vertical with
the spot's polarity, 90: horizontal, > 90: opposite polarity. A mean twist
of the field is absorbed by the fitted offset.

Output: one <out>/<cube tag>.npz per folder, arrays (nscan, nsect, nrad).

    python tools/penumbra_sectors.py /path/me_out_17w/* --out /path/pen_sectors
"""
import argparse
import glob
import os

import numpy as np
from astropy.io import fits
from scipy.ndimage import label, uniform_filter
from scipy.stats import binned_statistic

PL = dict(vlos=3, chi2=9, I=10, Blos=11, Btrans=12, azi=14)        # me_invert
PLW = dict(Blos=0, Blos_wing=1, Btrans=2, azi=3, Bhor_raw=9, chi2=10,
           I_core=11, I=12, Lmax=14)                                # wfa_invert
NSECT, DR, RMAX = 12, 0.25, 28.0
UMBRA = 0.6


def find_spot(d, hd, prev, plane=PL["I"], thr=UMBRA, rad=8.0):
    """Umbra centroid (full-frame px) of the largest dark structure, or of
    the one closest to the previous position (prev: HPLN, HPLT)."""
    pix = hd["PIXSCALE"]
    I4 = np.nan_to_num(np.asarray(d[plane, ::4, ::4], dtype=float), nan=1.0)
    I4[I4 <= 0] = 1.0
    sm = uniform_filter(I4, 5)
    if thr is None:                     # relative: halfway to the darkest
        thr = 0.5 * (np.percentile(sm, 0.02) + 1.0)
    lab, n = label(sm < thr)
    if n == 0:
        return None
    ny, nx = d.shape[1:]
    idx = np.arange(1, n + 1)
    size = np.bincount(lab.ravel())[1:]
    jj, ii = np.indices(lab.shape)
    cy = np.bincount(lab.ravel(), jj.ravel())[1:] / size * 4
    cx = np.bincount(lab.ravel(), ii.ravel())[1:] / size * 4
    xs = hd["XCEN"] + (cx - (nx - 1) / 2) * pix
    ys = hd["YCEN"] + (cy - (ny - 1) / 2) * pix
    score = size.astype(float)
    if prev is not None:
        score = np.where(np.hypot(xs - prev[0], ys - prev[1]) < rad, score, 0)
        if score.max() == 0:
            score = size.astype(float)
    k = int(np.argmax(score))
    return cx[k], cy[k], xs[k], ys[k], size[k] * (4 * pix) ** 2


def track_spot(d, hd, track):
    """Spot in the 8542 far-wing image: the largest dark structure within
    25 arcsec of the 6302 position at the nearest time (the WCS of the two
    lines can differ by several arcsec)."""
    t = np.datetime64(str(hd["DATE-OBS"])[:19])
    k = int(np.argmin(np.abs(track["t"] - t)))
    return find_spot(d, hd, (track["xs"][k], track["ys"][k]), PLW["I"], None, 25.0)


def analyse(path, prev, track=None, crops=False):
    wfa = track is not None
    pl = PLW if wfa else PL
    with fits.open(path, memmap=True) as h:
        hd, d = h[0].header, h[0].data
        pix = float(hd["PIXSCALE"])
        sp = track_spot(d, hd, track) if wfa else find_spot(d, hd, prev)
        if sp is None:
            return None
        cx, cy, xs, ys, area = sp
        ny, nx = d.shape[1:]
        H = int(RMAX / pix)
        y0, y1 = max(0, int(cy) - H), min(ny, int(cy) + H)
        x0, x1 = max(0, int(cx) - H), min(nx, int(cx) + H)
        c = {k: np.asarray(d[p, y0:y1:2, x0:x1:2], dtype=np.float32)
             for k, p in pl.items()}
        if "vlos" not in c:
            c["vlos"] = np.zeros_like(c["I"])
    yy, xx = np.indices(c["I"].shape, dtype=np.float32)
    xx = (xx * 2 + x0 - cx) * pix
    yy = (yy * 2 + y0 - cy) * pix
    r = np.hypot(xx, yy)
    psi = np.arctan2(yy, xx)
    ok = np.isfinite(c["Blos"]) & np.isfinite(c["I"]) & (r < RMAX)

    # geometry: direction to disc centre, local vertical at the spot
    mu_c = float(hd["MU"])
    rsun = np.hypot(hd["XCEN"], hd["YCEN"]) / np.sqrt(max(1 - mu_c ** 2, 1e-6))
    nvec = np.array([xs / rsun, ys / rsun,
                     np.sqrt(max(1 - (xs ** 2 + ys ** 2) / rsun ** 2, 0.0))])
    phi_dc = np.arctan2(-ys, -xs)
    theta = (psi - phi_dc + np.pi / NSECT) % (2 * np.pi)
    sect = np.minimum((theta / (2 * np.pi / NSECT)).astype(int), NSECT - 1)

    Is = uniform_filter(np.nan_to_num(c["I"], nan=1.0), 5)
    um = ok & (Is < (0.5 * (np.nanmin(Is[r < 6]) + 1.0) if wfa else UMBRA)) & (r < 12)
    pol = 1.0 if np.nanmedian(c["Blos"][um]) > 0 else -1.0 if um.any() else 1.0

    # azimuth reference: transverse field radial on average around the spot
    az = np.deg2rad(c["azi"])
    w = ok & (c["Btrans"] > 400) & (r > 2) & (r < 14) & ~um
    best = (0.0, 1.0, 0.0)
    for sense in (1.0, -1.0):
        z = np.exp(2j * (sense * az[w] - psi[w])).mean() if w.any() else 0
        if abs(z) >= best[2]:
            best = (-0.5 * np.angle(z), sense, abs(z))
    azoff, sense, align = best
    chi = sense * az + azoff
    bx, by = c["Btrans"] * np.cos(chi), c["Btrans"] * np.sin(chi)
    flip = np.sign(bx * xx + by * yy) != pol
    bx[flip] *= -1
    by[flip] *= -1
    br = bx * nvec[0] + by * nvec[1] + c["Blos"] * nvec[2]
    B = np.hypot(c["Blos"], c["Btrans"])
    with np.errstate(invalid="ignore", divide="ignore"):
        inc_loc = np.degrees(np.arccos(np.clip(pol * br / B, -1, 1)))
        inc_los = np.degrees(np.arccos(np.clip(pol * c["Blos"] / B, -1, 1)))
    bh = np.sqrt(np.clip(B ** 2 - br ** 2, 0, None))
    # radial outward component of the horizontal field direction is by
    # construction of the disambiguation; store v with the QS zero point
    v = c["vlos"] - float(hd.get("VQS", 0.0) or 0.0)
    # emergence signatures: opposite polarity, horizontal field in
    # granulation, upflows with horizontal field
    opp = pol * c["Blos"] < -150
    gran = c["I"] > 0.9

    nr = int(RMAX / DR)
    b = (sect * nr + np.minimum((r / DR).astype(int), nr - 1))[ok]
    edges = np.arange(NSECT * nr + 1) - 0.5
    q = dict(I=c["I"], Is=Is, B=B, Blos=c["Blos"], Btrans=c["Btrans"],
             Bvert=pol * br, Bhor=bh, inc_loc=inc_loc, inc_los=inc_los,
             vlos=v, chi2=c["chi2"],
             dark=(Is < UMBRA).astype(np.float32),
             dim=(Is < 0.93).astype(np.float32),
             opp=opp.astype(np.float32),
             oppflux=np.where(opp, np.abs(c["Blos"]), 0).astype(np.float32),
             hgran=(gran & (c["Btrans"] > 300)).astype(np.float32),
             up=((v < -0.7) & (c["Btrans"] > 300) & (c["I"] > 0.85)).astype(np.float32))
    if wfa:
        for k in ("vlos", "up", "dark", "dim"):
            q.pop(k)
        q.update(Bhor_raw=c["Bhor_raw"], I_core=c["I_core"],
                 Blos_wing=c["Blos_wing"], Lmax=c["Lmax"])
    out = {}
    for k, a in q.items():
        stat = "mean" if k in ("dark", "dim", "opp", "oppflux", "hgran", "up") else "median"
        out[k] = binned_statistic(b, a[ok], stat, edges)[0].reshape(
            NSECT, nr).astype(np.float32)
    out["npix"] = np.bincount(b, minlength=NSECT * nr).reshape(NSECT, nr)
    quiet = ok & (np.abs(c["Blos"]) < 100) & (c["I"] > 0.8) & (r > 18)
    out["bt_floor"] = float(np.nanmedian(c["Btrans"][quiet])) if quiet.any() else np.nan
    if crops:
        def small(a):
            n4 = (a.shape[0] // 2) * 2, (a.shape[1] // 2) * 2
            return a[:n4[0], :n4[1]].reshape(n4[0] // 2, 2, n4[1] // 2, 2).mean((1, 3)).astype(np.float16)
        keys = ("I_core", "Blos", "Btrans", "I") if wfa else ("I", "Blos", "Btrans", "vlos")
        out["crop"] = np.stack([small(v if k == "vlos" else c[k]) for k in keys])
        out["crop_x0"] = (x0 - cx) * pix
        out["crop_y0"] = (y0 - cy) * pix
    out.update(t=str(hd["DATE-OBS"]), xs=xs, ys=ys, mu=nvec[2], pol=pol,
               umbra_area=float(um.sum()) * (2 * pix) ** 2, dark_area=area,
               azoff=np.degrees(azoff), azsense=sense, azalign=align,
               contrast=float(np.std(c["I"][quiet])) if quiet.any() else np.nan,
               phi_dc=np.degrees(phi_dc), scan=int(hd.get("SCAN", -1)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folders", nargs="+", help="me_invert output folders (one cube each)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--scans", default=None, help="e.g. 0,37,74 (test)")
    ap.add_argument("--wfa-track", default=None,
                    help="folder with the 6302 results of this script: the inputs are "
                         "wfa_invert folders (Ca II 8542), the spot is taken from there")
    ap.add_argument("--crops", action="store_true",
                    help="also write <tag>_crops.npz: 4x binned images around the spot")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    track = None
    if args.wfa_track:
        tt = [np.load(f) for f in sorted(glob.glob(os.path.join(args.wfa_track, "6302*.npz")))
              if not f.endswith("_crops.npz")]
        track = dict(t=np.concatenate([z["t"] for z in tt]).astype("U19").astype("datetime64[s]"),
                     xs=np.concatenate([z["xs"] for z in tt]),
                     ys=np.concatenate([z["ys"] for z in tt]))
    for d in args.folders:
        files = sorted(glob.glob(os.path.join(d, "wfa_scan*.fits" if track else "me_scan*.fits")))
        if track is not None and files:      # same day only
            day = os.path.basename(os.path.normpath(d))[5:15]
            sel = track["t"].astype("datetime64[D]").astype(str) == day
            if not sel.any():
                print(f"{d}: no 6302 track for {day}, skipped", flush=True)
                continue
            trk = {k: v[sel] for k, v in track.items()}
        if args.scans:
            files = [files[int(s)] for s in args.scans.split(",") if int(s) < len(files)]
        res, prev = [], None
        for f in files:
            o = analyse(f, prev, trk if track is not None else None, args.crops)
            if o is None:
                print(f"{f}: no dark structure, skipped", flush=True)
                continue
            prev = (o["xs"], o["ys"])
            res.append(o)
            print(f"{os.path.basename(d)} scan {o['scan']:3d} {o['t'][11:19]} "
                  f"spot ({o['xs']:.0f}\", {o['ys']:.0f}\") mu {o['mu']:.3f} "
                  f"umbra {o['umbra_area']:.0f} arcsec2 az offset {o['azoff']:.0f} deg "
                  f"sense {o['azsense']:+.0f} align {o['azalign']:.2f} "
                  f"contrast {o['contrast']:.3f}", flush=True)
        if res:
            tag = os.path.basename(os.path.normpath(d))
            if args.crops:
                step = 2 if len(res) > 60 else 1
                shp = np.min([o["crop"].shape for o in res], axis=0)
                np.savez_compressed(
                    os.path.join(args.out, tag + "_crops.npz"),
                    crop=np.array([o["crop"][:, :shp[1], :shp[2]] for o in res[::step]]),
                    t=np.array([o["t"] for o in res[::step]]),
                    x0=np.array([o["crop_x0"] for o in res[::step]]),
                    y0=np.array([o["crop_y0"] for o in res[::step]]),
                    phi_dc=np.array([o["phi_dc"] for o in res[::step]]),
                    pix=4 * float(fits.getheader(files[0])["PIXSCALE"]))
            skip = ("crop", "crop_x0", "crop_y0")
            np.savez_compressed(os.path.join(args.out, tag + ".npz"),
                                r=(np.arange(int(RMAX / DR)) + 0.5) * DR,
                                **{k: np.array([o[k] for o in res]) for k in res[0]
                                   if k not in skip})
            print(f"-> {os.path.join(args.out, tag + '.npz')} ({len(res)} scans)", flush=True)


if __name__ == "__main__":
    main()
