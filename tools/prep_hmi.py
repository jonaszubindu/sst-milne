#!/usr/bin/env python
"""Turn HMI SHARP records into plain arrays for disambiguate_hmi.py, so the
cluster job needs no sunpy (run this where sunpy is installed).

For every 12-min record (files as written by get_hmi.py: CCD continuum and
magnetogram, CEA Br/Bt/Bp) the CCD maps are rotated north up (sunpy
Map.rotate), cropped to +-HALF arcsec around the spot, and the CEA vector
components are sampled at every pixel of that grid (HP -> Carrington,
bilinear; Map.reproject_to returns all NaN for this case). Written per
record: hmi_<YYYYmmdd_HHMMSS>.npz with
    cont, mag, Br, Bt, Bp   float32 on the north-up helioprojective grid
    Tx, Ty                  float64 helioprojective coordinates [arcsec]
    scale [arcsec/px], b0 [deg] (observer latitude), rsun [arcsec],
    t_obs (ISO), record (file stem)

    python prep_hmi.py --hmi DIR --out DIR --track "2025-06-17T07:35,-220,338" "2025-06-17T17:00,-143,325" ...

--track gives spot positions (time, Tx, Ty) at a few times; the crop centre
is interpolated linearly in time (per day).
"""
import argparse
import glob
import os
from datetime import datetime

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates
import sunpy.map


def centre(t, track):
    day = [(ti, x, y) for ti, x, y in track if ti.date() == t.date()]
    day.sort()
    ts = np.array([(ti - day[0][0]).total_seconds() for ti, _, _ in day])
    s = (t - day[0][0]).total_seconds()
    return (float(np.interp(s, ts, [x for _, x, _ in day])),
            float(np.interp(s, ts, [y for _, _, y in day])))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hmi", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--track", nargs="+", required=True, help="ISOTIME,Tx,Ty")
    ap.add_argument("--half", type=float, default=130.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    track = []
    for s in a.track:
        t, x, y = s.split(",")
        track.append((datetime.fromisoformat(t), float(x), float(y)))

    for cf in sorted(glob.glob(os.path.join(a.hmi, "hmi.sharp_720s.*.continuum.fits"))):
        stem = os.path.basename(cf)[:-len(".continuum.fits")]
        _, _, harp, st = stem.split(".")[:4]
        st = st.replace("_TAI", "")
        out = os.path.join(a.out, f"hmi_{st}.npz")
        if os.path.exists(out):
            continue
        t = datetime.strptime(st, "%Y%m%d_%H%M%S")
        if not any(ti.date() == t.date() for ti, _, _ in track):
            continue
        cont = sunpy.map.Map(cf).rotate(order=3)
        mag = sunpy.map.Map(cf.replace("continuum", "magnetogram")).rotate(order=3)
        cea = os.path.join(a.hmi, f"hmi.sharp_cea_720s.{harp}.{st}_TAI")
        br, bt, bp = (sunpy.map.Map(f"{cea}.{s}.fits") for s in ("Br", "Bt", "Bp"))

        tx0, ty0 = centre(t, track)
        c0 = cont.world_to_pixel(SkyCoord(tx0 * u.arcsec, ty0 * u.arcsec, frame=cont.coordinate_frame))
        sc = cont.scale.axis1.to_value(u.arcsec / u.pix)
        h = int(a.half / sc)
        x0 = max(0, int(c0[0].value) - h)
        y0 = max(0, int(c0[1].value) - h)
        x1 = min(cont.data.shape[1], int(c0[0].value) + h)
        y1 = min(cont.data.shape[0], int(c0[1].value) + h)
        yy, xx = np.mgrid[y0:y1, x0:x1]
        w = cont.pixel_to_world(xx * u.pix, yy * u.pix)
        Tx, Ty = w.Tx.to_value(u.arcsec), w.Ty.to_value(u.arcsec)
        on = np.isfinite(Tx) & np.isfinite(Ty)
        cx, cy = br.world_to_pixel(w)
        cx, cy = np.asarray(cx, float), np.asarray(cy, float)
        vec = {}
        for name, m in (("Br", br), ("Bt", bt), ("Bp", bp)):
            v = map_coordinates(np.asarray(m.data, float), [np.nan_to_num(cy, nan=-1), np.nan_to_num(cx, nan=-1)],
                                order=1, mode="constant", cval=np.nan)
            v[~on] = np.nan
            vec[name] = v.astype(np.float32)
        np.savez_compressed(out, cont=cont.data[y0:y1, x0:x1].astype(np.float32),
                            mag=mag.data[y0:y1, x0:x1].astype(np.float32), Tx=Tx, Ty=Ty,
                            scale=sc, b0=float(cont.observer_coordinate.lat.deg),
                            rsun=float(cont.rsun_obs.to_value(u.arcsec)),
                            t_obs=cont.date.isot, record=stem, **vec)
        print("ok", out, cont.data[y0:y1, x0:x1].shape, flush=True)


if __name__ == "__main__":
    main()
