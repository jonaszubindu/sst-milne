#!/usr/bin/env python
"""180-degree disambiguation of me_invert.py scans and the field in the
local frame (vertical B_z, horizontal B_w west, B_n north), for selected
scans. Self-contained: numpy, scipy, astropy; no HMI data.

Why: off disc centre a nearly horizontal field of the spot's polarity
can show the opposite polarity in B_los. Whether opposite-polarity
patches are real (B_z opposite) or projection depends on the field
vector in the local frame, and for transverse fields also on which of
the two azimuth solutions is right. Every pixel is therefore classified
by BOTH solutions:

    robust opposite    B_z opposite to the spot for both solutions
    ambiguous          one solution gives B_z of the spot's sign
                       (projection), the other the opposite sign

A pixel with B_los opposite to the spot can never be "projection" for
both solutions (their B_z average to B_los * mu), so the projection
reading always rests on the azimuth choice; the rows "opp B_z <method>"
of the summary give what each choice implies.

Azimuth choice, three independent ways (all written out):
    pot     acute angle to the potential field of B_los / mu
            (FFT, local plane, 4x binned)
    smooth  pot, then iterated: each pixel with B_trans > --min-bt takes
            the solution closer to the mean local-frame vector of its
            neighbours (--smooth-px window, --iter passes)
    radial  transverse field along the radius from the umbra centroid,
            outward for the spot's polarity (the assumption of
            penumbra_sectors.py)

Geometry per pixel from XCEN, YCEN, PIXSCALE of the scan (SSTRED WCS:
HPLN along +x, HPLT along +y, i.e. north up), B0 from the date (Meeus),
P = 0. Azimuth convention of me_invert.py / pyMilne (as STiC):
B_x = -B_trans sin(azi), B_y = B_trans cos(azi), x west, y north,
B_los > 0 towards the observer.

Output per scan in --out: <tag>_scanNNNN_dis.fits (planes in PAR00..,
float32), <tag>_scanNNNN_dis.png (quicklook) and <tag>_scanNNNN_crop.npz
(2x binned +-32 arcsec around the spot, for local plots); one line per
scan and sector table in summary.txt.

    python tools/disambiguate_me.py --out /path/dis \\
        me_out_17w/6302_2025-06-17T07-35-06:0,37,74 me_out_25w/6302_2025-06-25T06-55-30:0,67,134
"""
import argparse
import glob
import os
import sys
from datetime import datetime

import numpy as np
from astropy.io import fits
from scipy.ndimage import uniform_filter, zoom

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from penumbra_sectors import find_spot          # noqa: E402

P_BLOS, P_BT, P_AZI, P_I, P_CHI2, P_VLOS = 11, 12, 14, 10, 9, 3
PLANES = ["Bz_smooth", "Bw_smooth", "Bn_smooth", "Bz_pot", "Bz_radial",
          "Bz_plus", "Bz_minus", "class", "flip_smooth", "flip_pot",
          "flip_radial", "Blos", "Btrans", "I_wing", "vlos", "mu"]
CLASS = {0: "no data", 1: "robust opposite", 3: "ambiguous", 4: "spot polarity in B_los"}


def solar_b0_rsun(t):
    """Heliographic latitude of disc centre B0 [deg] (Meeus ch. 29) and the
    apparent solar radius [arcsec]."""
    jd = (t - datetime(2000, 1, 1, 12)).total_seconds() / 86400 + 2451545.0
    T = (jd - 2451545.0) / 36525
    L0 = 280.46646 + 36000.76983 * T
    M = np.radians(357.52911 + 35999.05029 * T)
    C = (1.914602 - 0.004817 * T) * np.sin(M) + 0.019993 * np.sin(2 * M) + 0.000289 * np.sin(3 * M)
    lam = np.radians(L0 + C - 0.00569)
    K = np.radians(73.6667 + 1.3958333 * (jd - 2396758) / 36525)
    b0 = np.degrees(np.arcsin(np.sin(lam - K) * np.sin(np.radians(7.25))))
    e = 0.016708634
    nu = M + np.radians(C)
    r_au = 1.000001018 * (1 - e * e) / (1 + e * np.cos(nu))
    return b0, 959.63 / r_au


def geometry(hd, shape):
    """Per pixel: unit vectors (3, ny, nx) of the local west, north and
    vertical directions in the image frame (x west, y north, z observer)."""
    ny, nx = shape
    pix = float(hd["PIXSCALE"])
    t = datetime.fromisoformat(str(hd["DATE-OBS"])[:26])
    b0, rsun = solar_b0_rsun(t)
    tx = hd["XCEN"] + (np.arange(nx) - (nx - 1) / 2) * pix
    ty = hd["YCEN"] + (np.arange(ny) - (ny - 1) / 2) * pix
    x, y = np.meshgrid(tx / rsun, ty / rsun)
    z = np.sqrt(np.clip(1 - x * x - y * y, 0, None))
    r = np.stack([x, y, z])
    pole = np.array([0.0, np.cos(np.radians(b0)), np.sin(np.radians(b0))])[:, None, None]
    ew = np.cross(pole, r, axis=0)
    ew /= np.linalg.norm(ew, axis=0)
    en = np.cross(r, ew, axis=0)
    return ew, en, r, b0, rsun


def potential_local(bz, pix_arcsec, rsun):
    """Potential field (Bw, Bn) at z = 0 of the vertical field bz on the
    image grid taken as the local plane; zero-padded FFT."""
    ny, nx = bz.shape
    pad = np.zeros((2 * ny, 2 * nx))
    pad[:ny, :nx] = np.nan_to_num(bz)
    pad[:ny, :nx] -= pad[:ny, :nx].mean()
    ky = np.fft.fftfreq(2 * ny)[:, None]
    kx = np.fft.fftfreq(2 * nx)[None, :]
    k = np.hypot(kx, ky)
    k[0, 0] = 1.0
    f = np.fft.fft2(pad)
    bw = np.real(np.fft.ifft2(-1j * kx / k * f))[:ny, :nx]
    bn = np.real(np.fft.ifft2(-1j * ky / k * f))[:ny, :nx]
    return bw, bn


def to_local(bx, by, bl, ew, en, r):
    v = np.stack([bx, by, bl])
    return (v * ew).sum(0), (v * en).sum(0), (v * r).sum(0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("frames", nargs="+", help="me_invert folder:scan,scan,...")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-bt", type=float, default=200.0,
                    help="transverse field [G] above which the azimuth is used (else: weak)")
    ap.add_argument("--opp", type=float, default=150.0,
                    help="|B_los| [G] of the opposite polarity counted as a patch")
    ap.add_argument("--smooth-px", type=int, default=9, help="window of the smoothing step [px]")
    ap.add_argument("--iter", type=int, default=15)
    ap.add_argument("--bin", type=int, default=4, help="binning for the potential field")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    summ = open(os.path.join(args.out, "summary.txt"), "a")

    for spec in args.frames:
        folder, scans = spec.rsplit(":", 1)
        tag = os.path.basename(os.path.normpath(folder))
        for s in [int(x) for x in scans.split(",")]:
            path = os.path.join(folder, f"me_scan{s:04d}.fits")
            if not os.path.exists(path):
                print(f"{path}: missing, skipped", flush=True)
                continue
            with fits.open(path, memmap=True) as h:
                hd, d = h[0].header, h[0].data
                blos = np.asarray(d[P_BLOS], dtype=np.float64)
                bt = np.asarray(d[P_BT], dtype=np.float64)
                azi = np.radians(np.asarray(d[P_AZI], dtype=np.float64))
                Iw = np.asarray(d[P_I], dtype=np.float32)
                vlos = np.asarray(d[P_VLOS], dtype=np.float32) - float(hd.get("VQS", 0) or 0)
                sp = find_spot(d, hd, None)
            ok = np.isfinite(blos) & np.isfinite(bt) & np.isfinite(azi)
            ew, en, r, b0, rsun = geometry(hd, blos.shape)
            mu = r[2]
            pix = float(hd["PIXSCALE"])
            ny, nx = blos.shape

            # the two solutions in the local frame
            bx, by = -bt * np.sin(azi), bt * np.cos(azi)
            w1, n1, z1 = to_local(bx, by, blos, ew, en, r)
            w2, n2, z2 = to_local(-bx, -by, blos, ew, en, r)

            # spot polarity and position
            cx, cy = sp[0], sp[1]
            yy, xx = np.indices(blos.shape)
            rr = np.hypot(xx - cx, yy - cy) * pix
            um = ok & (rr < 5) & (Iw < 0.6)
            pol = 1.0 if np.nanmedian(blos[um]) > 0 else -1.0

            # (1) potential field acute angle
            b = args.bin
            nyb, nxb = ny // b * b, nx // b * b
            bzb = np.nan_to_num(blos / np.maximum(mu, 0.2))[:nyb, :nxb].reshape(
                nyb // b, b, nxb // b, b).mean((1, 3))
            pw, pn = potential_local(bzb, pix * b, rsun)
            pw = zoom(pw, b, order=1)[:ny, :nx]
            pn = zoom(pn, b, order=1)[:ny, :nx]
            pw = np.pad(pw, ((0, ny - pw.shape[0]), (0, nx - pw.shape[1])), mode="edge")
            pn = np.pad(pn, ((0, ny - pn.shape[0]), (0, nx - pn.shape[1])), mode="edge")
            # potential vector in the image frame, transverse part
            pz = zoom(bzb, b, order=1)
            pz = np.pad(pz, ((0, ny - pz.shape[0]), (0, nx - pz.shape[1])), mode="edge")
            pimg = pw * ew + pn * en + pz * r
            flip_pot = (bx * pimg[0] + by * pimg[1]) < 0

            # (2) smoothing in the local frame, started from (1)
            strong = ok & (bt > args.min_bt)
            flip = flip_pot.copy()
            for it in range(args.iter):
                W = np.where(flip, w2, w1)
                N = np.where(flip, n2, n1)
                Z = np.where(flip, z2, z1)
                m = strong.astype(np.float64)
                mw = uniform_filter(np.nan_to_num(W) * m, args.smooth_px)
                mn = uniform_filter(np.nan_to_num(N) * m, args.smooth_px)
                mz = uniform_filter(np.nan_to_num(Z) * m, args.smooth_px)
                d1 = w1 * mw + n1 * mn + z1 * mz
                d2 = w2 * mw + n2 * mn + z2 * mz
                new = np.where(strong, d2 > d1, flip)
                changed = int((new != flip).sum())
                flip = new
                if changed < 0.0002 * strong.sum():
                    break
            flip_smooth = flip

            # (3) radial from the umbra centroid
            dx, dy = (xx - cx), (yy - cy)
            radial_img = pol * (bx * dx + by * dy)      # >0: points outward for pol>0
            flip_rad = radial_img < 0

            Bz_s = np.where(flip_smooth, z2, z1)
            Bw_s = np.where(flip_smooth, w2, w1)
            Bn_s = np.where(flip_smooth, n2, n1)
            Bz_p = np.where(flip_pot, z2, z1)
            Bz_r = np.where(flip_rad, z2, z1)

            opp_los = ok & (pol * blos < -args.opp)
            cls = np.zeros(blos.shape, np.int8)
            cls[ok & (pol * blos >= -args.opp)] = 4
            robust_opp = opp_los & (pol * z1 < 0) & (pol * z2 < 0)
            cls[robust_opp] = 1
            cls[opp_los & ~robust_opp] = 3

            # write
            out = np.stack([Bz_s, Bw_s, Bn_s, Bz_p, Bz_r, z1, z2, cls, flip_smooth,
                            flip_pot, flip_rad, blos, bt, Iw, vlos, mu]).astype(np.float32)
            out[:, ~ok] = np.nan
            ho = fits.Header()
            for k in ("DATE-OBS", "SCAN", "MU", "XCEN", "YCEN", "PIXSCALE", "CUBE"):
                if k in hd:
                    ho[k] = hd[k]
            for i, nm in enumerate(PLANES):
                ho[f"PAR{i:02d}"] = nm
            ho["B0"] = (round(b0, 3), "heliographic latitude of disc centre [deg]")
            ho["POL"] = (pol, "spot polarity in B_los")
            ho["SPOTX"], ho["SPOTY"] = round(float(cx), 1), round(float(cy), 1)
            ho["MINBT"], ho["OPPG"] = args.min_bt, args.opp
            ho["SMOOTHPX"], ho["NITER"] = args.smooth_px, it + 1
            for k, v in CLASS.items():
                ho[f"CLASS{k}"] = v
            base = os.path.join(args.out, f"{tag}_scan{s:04d}")
            fits.PrimaryHDU(out, ho).writeto(base + "_dis.fits", overwrite=True)

            # crop for local plots: 2x binned, +-32 arcsec
            H = int(32 / pix)
            y0, y1 = max(0, int(cy) - H), min(ny, int(cy) + H)
            x0, x1 = max(0, int(cx) - H), min(nx, int(cx) + H)
            sub = out[:, y0:y1, x0:x1]
            sy, sx = (sub.shape[1] // 2) * 2, (sub.shape[2] // 2) * 2
            sub = sub[:, :sy, :sx].reshape(len(PLANES), sy // 2, 2, sx // 2, 2)
            with np.errstate(invalid="ignore"):
                import warnings
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    crop = np.nanmean(sub, axis=(2, 4)).astype(np.float16)
            crop[7] = sub[7, :, 0, :, 0]          # class: no averaging
            np.savez_compressed(base + "_crop.npz", crop=crop, planes=np.array(PLANES),
                                pix=2 * pix, x0=(x0 - cx) * pix, y0=(y0 - cy) * pix,
                                t=str(hd["DATE-OBS"]), pol=pol, b0=b0,
                                xs=hd["XCEN"] + (cx - (nx - 1) / 2) * pix,
                                ys=hd["YCEN"] + (cy - (ny - 1) / 2) * pix)

            # summary: ring 5-16 arcsec, sectors of 30 deg from the disc-centre direction
            xs = hd["XCEN"] + (cx - (nx - 1) / 2) * pix
            ys = hd["YCEN"] + (cy - (ny - 1) / 2) * pix
            phi_dc = np.arctan2(-ys, -xs)
            th = (np.arctan2(dy, dx) - phi_dc + np.pi / 12) % (2 * np.pi)
            sect = np.minimum((th / (np.pi / 6)).astype(int), 11)
            ring = ok & (rr > 5) & (rr < 16)
            agree_ps = np.mean(flip_pot[strong & ring] == flip_smooth[strong & ring])
            agree_rs = np.mean(flip_rad[strong & ring] == flip_smooth[strong & ring])
            line = (f"{tag} scan {s:4d} {str(hd['DATE-OBS'])[:19]} B0 {b0:+.2f} pol {pol:+.0f} "
                    f"spot ({xs:.0f}\",{ys:.0f}\") iter {it + 1} | flips agree pot/smooth "
                    f"{agree_ps:.2f} radial/smooth {agree_rs:.2f}")
            rows = []
            for name, sel in (("opp B_los area %", opp_los),
                              ("robust opposite %", robust_opp),
                              ("ambiguous %", cls == 3),
                              ("opp B_z smooth %", ring & (pol * Bz_s < -args.opp)),
                              ("opp B_z pot %", ring & (pol * Bz_p < -args.opp)),
                              ("opp B_z radial %", ring & (pol * Bz_r < -args.opp))):
                rows.append(f"  {name:22s}" + " ".join(
                    f"{100 * (sel & ring & (sect == k)).sum() / max((ring & (sect == k)).sum(), 1):5.1f}"
                    for k in range(12)))
            txt = line + "\n  sector (0 = disc centre)" + "".join(f"{k:6d}" for k in range(12)) + "\n" + "\n".join(rows)
            print(txt, flush=True)
            summ.write(txt + "\n")
            summ.flush()

            # quicklook
            try:
                import matplotlib
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
                from matplotlib.colors import ListedColormap
                c = crop.astype(np.float32)
                e = [float(x0 - cx) * pix, float(x1 - cx) * pix, float(y0 - cy) * pix, float(y1 - cy) * pix]
                fig, ax = plt.subplots(2, 3, figsize=(15, 10))
                panels = [(13, "I wing", "gray", 0.4, 1.15), (11, "B_los [G]", "RdBu_r", -600, 600),
                          (0, "B_z local, smooth [G]", "RdBu_r", -600, 600),
                          (5, "B_z, solution as measured [G]", "RdBu_r", -600, 600),
                          (6, "B_z, other solution [G]", "RdBu_r", -600, 600)]
                for a, (p, t_, cm, v0, v1) in zip(ax.flat, panels):
                    a.imshow(c[p], origin="lower", cmap=cm, vmin=v0, vmax=v1, extent=e)
                    a.set_title(t_)
                cm5 = ListedColormap(["white", "red", "lightgray", "orange", "white"])
                a = ax.flat[5]
                a.imshow(c[13], origin="lower", cmap="gray", vmin=0.4, vmax=1.15, extent=e, alpha=0.5)
                a.imshow(np.ma.masked_where((c[7] == 0) | (c[7] == 4), c[7]), origin="lower",
                         cmap=cm5, vmin=-0.5, vmax=4.5, extent=e, interpolation="nearest")
                a.set_title("opposite B_los: red robust, orange depends on azimuth")
                for a in ax.flat:
                    a.plot([0, 30 * np.cos(phi_dc)], [0, 30 * np.sin(phi_dc)], "g-", lw=1)
                    a.set_xlim(-30, 30)
                    a.set_ylim(-30, 30)
                fig.suptitle(f"{tag} scan {s}  {str(hd['DATE-OBS'])[:19]}  (green: towards disc centre)")
                plt.tight_layout()
                plt.savefig(base + "_dis.png", dpi=70)
                plt.close()
            except Exception as exc:                        # plotting is optional
                print(f"  quicklook failed: {exc}", flush=True)
    summ.close()


if __name__ == "__main__":
    main()
