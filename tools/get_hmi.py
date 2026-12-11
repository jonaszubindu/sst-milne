"""Download HMI SHARP CEA vector field (Br, Bt, Bp) and CCD continuum for
given times without a JSOC export (no e-mail): segment files are fetched
directly and the DRMS keywords are written into their headers.

    python get_hmi.py --harp 13354 --times 2025-06-17T07:35 2025-06-17T07:48 ... --out hmi
"""
import argparse, os, urllib.request
from datetime import datetime, timedelta
import numpy as np
import drms
from astropy.io import fits

SKIP = {"BLANK", "BSCALE", "BZERO", "SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "EXTEND"}


def t_rec(t):
    """nearest 12-min HMI record time"""
    t = datetime.fromisoformat(t)
    m = round((t.hour * 60 + t.minute + t.second / 60) / 12) * 12
    return datetime(t.year, t.month, t.day) + timedelta(minutes=m)


def fetch(client, series, harp, tr, segs, out):
    jt = tr.strftime("%Y.%m.%d_%H:%M:%S_TAI")
    stamp = tr.strftime("%Y%m%d_%H%M%S")
    todo = [s for s in segs if not os.path.exists(f"{out}/{series}.{harp}.{stamp}_TAI.{s}.fits")]
    if not todo:
        return
    k, paths = client.query(f"{series}[{harp}][{jt}]", key="**ALL**", seg=",".join(todo))
    if len(k) == 0:
        print("no record", series, harp, jt)
        return
    for s in todo:
        tmp = f"{out}/tmp_{s}.fits"
        urllib.request.urlretrieve("http://jsoc.stanford.edu" + paths[s].iloc[0], tmp)
        with fits.open(tmp) as h:
            data = next(x.data for x in h if x.data is not None).astype(np.float32)
        hd = fits.Header()
        for key, v in k.iloc[0].items():
            if key.upper() in SKIP or len(key) > 8 or v is None:
                continue
            if isinstance(v, (float, np.floating)) and not np.isfinite(v):
                continue
            try:
                hd[key] = v.item() if hasattr(v, "item") else v
            except Exception:
                pass
        hd["SEGMENT"] = s
        fits.PrimaryHDU(data, hd).writeto(f"{out}/{series}.{harp}.{stamp}_TAI.{s}.fits", overwrite=True)
        os.remove(tmp)
    print("ok", series, harp, jt, todo, flush=True)


ap = argparse.ArgumentParser()
ap.add_argument("--harp", type=int, required=True)
ap.add_argument("--times", nargs="+", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
c = drms.Client()
for tr in sorted({t_rec(t) for t in a.times}):
    fetch(c, "hmi.sharp_cea_720s", a.harp, tr, ["Br", "Bt", "Bp"], a.out)
    fetch(c, "hmi.sharp_720s", a.harp, tr, ["continuum", "magnetogram"], a.out)
