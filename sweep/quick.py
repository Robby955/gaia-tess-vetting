import json, sys, time, zipfile, io, os
from pathlib import Path
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import BoxLeastSquares
from astropy.time import Time
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
from download import R
from run import differences


def mad(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def light(t, path):
    with (
        zipfile.ZipFile(path) as z,
        fits.open(io.BytesIO(z.read(z.namelist()[0])), memmap=False) as h,
    ):
        dat = h[1].data
        w = WCS(h[2].header)
        xy = w.all_world2pix([[t.ra, t.dec]], 0)[0]
        times = dat["TIME"].astype(float)
        cube = dat["FLUX"].astype("f4")
        valid = (
            (dat["QUALITY"] == 0)
            & np.isfinite(times)
            & np.isfinite(cube).all(axis=(1, 2))
        )
        cad = np.nanmedian(np.diff(times))
        times, cube = times[valid], cube[valid]
    if len(times) < 40:
        raise ValueError("few usable cadences")
    med = np.median(cube[:: max(1, len(cube) // 450)], axis=0)
    sky = med <= np.percentile(med, 20)
    cube -= np.median(cube[:, sky], axis=1)[:, None, None]
    x, y = xy
    yy, xx = np.indices(cube.shape[1:])
    aperture = (xx - x) ** 2 + (yy - y) ** 2 <= 1.6**2
    raw = cube[:, aperture].sum(axis=1)
    ok = np.isfinite(raw) & (raw > 0)
    times, cube, raw = times[ok], cube[ok], raw[ok]
    trend = np.empty_like(raw)
    chunks = np.split(np.arange(len(raw)), np.flatnonzero(np.diff(times) > 0.18) + 1)
    for chunk in chunks:
        trend[chunk] = median_filter(
            raw[chunk],
            size=min(int(1.1 / cad) // 2 * 2 + 1, len(chunk) // 2 * 2 + 1),
            mode="nearest",
        )
    f = raw / trend - 1
    scale = max(mad(f), 1e-5)
    good = np.isfinite(f) & (f < max(0.08, 10 * scale)) & (f > -0.6)
    times, cube, f = times[good], cube[good], f[good]
    d = dict(t=times, cube=cube, cadence=cad, ref=med, pair=np.array([xy]))
    return d, f, w


def search(t, d, f):
    time = d["t"]
    bins = np.floor((time - time[0]) * 48).astype(int)
    n = np.bincount(bins)
    valid = n > 0
    tb = np.bincount(bins, weights=time)[valid] / n[valid]
    fb = np.bincount(bins, weights=f)[valid] / n[valid]
    if len(tb) < 50:
        raise ValueError("too few bins for period search")
    bls = BoxLeastSquares(tb, fb)
    winners = []
    hi = min(15.0, (time[-1] - time[0]) * 0.55)
    periods = 1 / np.linspace(1 / hi, 1 / 0.5, 4300)
    out = bls.power(periods, [0.045, 0.08, 0.13, 0.2], oversample=5)
    order = np.argsort(-out.power)
    freq = []
    for i in order:
        fr = 1 / out.period[i]
        if any(abs(fr - q) < 0.45 / (tb[-1] - tb[0]) for q in freq):
            continue
        freq.append(fr)
        winners.append(
            (
                "TESS",
                float(out.period[i]),
                float(out.transit_time[i]),
                float(out.duration[i]),
            )
        )
        if len(freq) >= 4:
            break
    p = t.transit_period
    # Gaia reference epochs are barycentric JD in TCB minus 2455197.5.
    g0 = (
        Time(t.transit_reference_time + 2455197.5, format="jd", scale="tcb").tdb.jd
        - 2457000
    )
    phase0 = g0 + round((tb.mean() - g0) / p) * p
    winners.append(("Gaia fixed", p, phase0, np.clip(t.transit_duration, 0.04, 0.25)))
    if p < 1.5 * (time[-1] - time[0]):
        out = bls.power(np.array([p]), [0.045, 0.08, 0.13, 0.2], oversample=5)
        winners.append(
            (
                "Gaia P / local epoch",
                p,
                float(out.transit_time[0]),
                float(out.duration[0]),
            )
        )
    return winners, g0


def vet(d, w, p, ep, dur, t):
    core = max(0.018, min(0.08, 0.4 * dur))
    lo = max(0.085, 0.8 * dur)
    hi = min(0.37 * p, max(lo + 0.065, 1.7 * dur))
    if hi <= lo:
        return
    events = differences(d, p, ep, core, lo, hi)
    if len(events) < 2:
        return
    im = np.array([r[1] for r in events])
    depth = np.array([r[2] for r in events])
    if np.mean(depth > 0) < 0.67 or depth.mean() <= 0:
        return
    xy = d["pair"][0]
    yy, xx = np.indices(im.shape[1:])
    keep = (abs(xx - np.round(xy[0])) <= 3) & (abs(yy - np.round(xy[1])) <= 3)
    gx, gy = np.gradient(d["ref"])
    B = np.stack([np.ones(keep.sum()), xx[keep], yy[keep], gx[keep], gy[keep]], axis=1)
    U, S, _ = np.linalg.svd(B, full_matrices=False)
    U = U[:, S > S[0] * 1e-10]
    proj = np.eye(keep.sum()) - U @ U.T

    def tpl(off):
        v = proj @ np.exp(
            -0.5
            * ((xx[keep] - xy[0] - off[0]) ** 2 + (yy[keep] - xy[1] - off[1]) ** 2)
            / 0.8**2
        )
        return v / np.linalg.norm(v)

    dat = im[:, keep] @ proj
    v = dat.mean(axis=0)
    grid = np.array(
        [(a, b) for a in np.arange(-2.75, 3, 0.5) for b in np.arange(-2.75, 3, 0.5)]
    )
    templates = np.array([tpl(z) for z in grid])
    z = grid[np.argmax(templates @ v)]

    def opt(v, guess):
        def obj(off):
            unit = tpl(off)
            return v - max(0, v @ unit) * unit

        return least_squares(obj, guess, bounds=(-3.4, 3.4), max_nfev=60).x

    best = opt(v, z)
    unit = tpl(best)
    amp = dat @ unit
    snr = amp.mean() / (amp.std(ddof=1) / np.sqrt(len(amp)) + 1e-9)
    a, b = w.all_pix2world(np.array([xy, xy + best]), 0)
    e, n = (b - a) * np.array([np.cos(np.deg2rad(t.dec)), 1]) * 3600
    half = np.mean(dat[::2], axis=0)
    other = np.mean(dat[1::2], axis=0)
    delta = np.linalg.norm(opt(half, best) - opt(other, best)) * 21
    return dict(
        n=len(im),
        depth=depth.mean(),
        frac_positive=float(np.mean(depth > 0)),
        off=np.hypot(e, n),
        east=e,
        north=n,
        snr=snr,
        split_arcsec=delta,
        core=core,
        lo=lo,
        hi=hi,
        peak_frac=max(amp) / max(1e-6, amp.sum()),
        score=float(unit @ v),
    )


def process(t, sector_override=None):
    root = R / t.source_id
    sectors = sorted(
        set(
            int(r["sector"])
            for r in json.loads((root / "sectors.json").read_text())["results"]
        )
    )
    if not sectors:
        return dict(status="no coverage", rows=[])
    s = sectors[0] if sector_override is None else sector_override
    paths = list(root.glob(f"sector-{s}-*.zip"))
    if not paths:
        return None
    d, f, w = light(t, paths[0])
    models, g0 = search(t, d, f)
    rows = []
    for method, p, ep, dur in models:
        r = vet(d, w, p, ep, dur, t)
        if r:
            r.update(
                method=method,
                p=p,
                t0=ep,
                duration=dur,
                source_id=t.source_id,
                id=t.gaia_candidate_id,
                sector=s,
                nsectors=len(sectors),
                gperiod=t.transit_period,
                gaia_epoch=g0,
                ra=t.ra,
                dec=t.dec,
            )
            rows.append(r)
    return dict(status="searched", rows=rows, discovery_sector=s)


def safe(t):
    try:
        res = process(t)
    except Exception as e:
        res = dict(status=repr(e), rows=[])
    if res is not None:
        dest = R / t.source_id / "quick.json"
        dest.write_text(json.dumps(res))
    return t.source_id


if __name__ == "__main__":
    targets = pd.read_csv(R / "parent.csv", dtype={"source_id": str}).query(
        'source_id!="4322678498023745792"'
    )
    targets = [SimpleNamespace(**x) for x in targets.to_dict("records")]
    with ProcessPoolExecutor(3) as pool:
        for pass_idx in range(600):
            jobs = [
                t
                for t in targets
                if not (R / t.source_id / "quick.json").exists()
                and (R / t.source_id / "sectors.json").exists()
                and (
                    any((R / t.source_id).glob("sector-*-*.zip"))
                    or not json.loads((R / t.source_id / "sectors.json").read_text())[
                        "results"
                    ]
                )
            ]
            if jobs:
                for f in as_completed([pool.submit(safe, t) for t in jobs]):
                    f.result()
            n = sum((R / t.source_id / "quick.json").exists() for t in targets)
            if jobs:
                print("processed", n, flush=True)
            if n == len(targets):
                break
            time.sleep(2)
