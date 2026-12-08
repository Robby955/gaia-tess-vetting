import ast, types, sys, json, os, time, traceback, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
from scipy.optimize import least_squares
from astropy.time import Time
from download import R, fetch

shared = R / "prfs"
shared.mkdir(exist_ok=True)


def module(t, s, path):
    src = (R.parent / "analysis.py").read_text()
    # Reuse the audited pilot routine definitions. Each worker owns its target parameters.
    wanted = {
        "mad",
        "cached",
        "read_sector",
        "detector_prf",
        "response",
        "register",
        "build_fit",
        "on_sky",
    }
    tree = ast.parse(src)
    body = [
        n
        for n in tree.body
        if isinstance(n, (ast.Import, ast.ImportFrom))
        or (isinstance(n, ast.FunctionDef) and n.name in wanted)
    ]
    mod = types.ModuleType("pilot")
    mod.Y, mod.X = np.indices((15, 15))
    exec(
        compile(ast.Module(body=body, type_ignores=[]), str(R / "pilot"), "exec"),
        mod.__dict__,
    )
    mod.TARGET = t.source_id
    mod.RA = t.ra
    mod.DEC = t.dec
    mod.Y, mod.X = np.indices((15, 15))
    mod.CACHE = shared
    mod.PRF_ROOT = "https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/" + (
        "start_s0001" if s < 4 else "start_s0004"
    )

    # Calibrations at the same detector can be requested together. Keep scratch files private to each process.
    def cached(name, url):
        path = shared / (("early-" if s < 4 else "") + name)
        if not path.exists():
            import requests

            r = requests.get(url, timeout=(10, 75))
            r.raise_for_status()
            tmp = path.with_suffix(path.suffix + f".{os.getpid()}.part")
            tmp.write_bytes(r.content)
            tmp.replace(path)
        return path

    mod.cached = cached
    mod.field = pd.read_csv(
        R / t.source_id / "field.csv", dtype={"source_id": str}
    ).set_index("source_id")
    if t.source_id not in mod.field.index:
        sep = (
            np.hypot(
                (mod.field.ra - t.ra) * np.cos(np.deg2rad(t.dec)), mod.field.dec - t.dec
            )
            * 3600
        )
        if sep.min() < 0.8:
            mod.field = mod.field.rename(index={sep.idxmin(): t.source_id})
        else:
            raise ValueError("No matching DR3 registration source")
    mod.archives = {s: path}
    return mod


def differences(d, p, t0, core, lo, hi):
    t = d["t"]
    cycle = np.rint((t - t0) / p).astype(int)
    delta = t - (t0 + cycle * p)
    ap_grid = np.indices(d["ref"].shape)
    x, y = d["pair"][0]
    ap = (ap_grid[1] - x) ** 2 + (ap_grid[0] - y) ** 2 <= 2**2
    series = []
    for n in np.unique(cycle):
        idx = np.flatnonzero(cycle == n)
        dt = delta[idx]
        masks = [np.abs(dt) <= core, (dt >= -hi) & (dt <= -lo), (dt >= lo) & (dt <= hi)]
        ni, nl, nr = [m.sum() for m in masks]
        if (
            min(ni, nl, nr) < 2
            or min(ni / (2 * core), nl / (hi - lo), nr / (hi - lo)) * d["cadence"]
            < 0.48
        ):
            continue
        tmid, l, r = [dt[m].mean() for m in masks]
        a, b, c = [d["cube"][idx[m]].mean(axis=0) for m in masks]
        base = b + (c - b) * (tmid - l) / (r - l)
        image = base - a
        series.append((int(n), image, 100 * image[ap].sum() / base[ap].sum()))
    return series


def process(item, archive_path=None):
    t, s, path, core, lo, hi = item
    m = module(t, s, path)
    d = m.read_sector(s)
    d["prf"] = m.detector_prf(d)
    cat = d["cat"]
    base = cat.loc[t.source_id, ["x", "y"]].to_numpy(float)
    near = cat[np.hypot(cat.x - base[0], cat.y - base[1]) < 3.2].copy()
    near = near.loc[[t.source_id] + [i for i in near.index if i != t.source_id]]
    if len(near) < 2:
        raise ValueError("No candidate neighbor")
    d["shift"] = m.register(d, exclude_pair=True)
    d["pair"] = near[["x", "y"]].iloc[:2].to_numpy() + d["shift"]
    # Fit the same plane and pointing terms to all sources over a 9x9 region.
    delta = np.max(
        np.abs(np.stack([m.X - round(d["pair"][0, 0]), m.Y - round(d["pair"][0, 1])])),
        axis=0,
    )
    mask = delta <= 4
    gx, gy = np.gradient(d["ref"])
    B = np.stack(
        [np.ones(mask.sum()), m.X[mask] - 7, m.Y[mask] - 7, gx[mask], gy[mask]], axis=1
    )
    U, S, _ = np.linalg.svd(B, full_matrices=False)
    U = U[:, S > S[0] * 1e-10]
    P = np.eye(mask.sum()) - U @ U.T

    def template(pos):
        return P @ m.response(d["prf"], pos, m.X[mask], m.Y[mask])

    xy = near[["x", "y"]].to_numpy() + d["shift"]
    model = np.stack([template(pos) for pos in xy])
    norm = np.linalg.norm(model, axis=1)
    unit = model / norm[:, None]

    def locate(y):
        coarse = (unit @ y).argmax()

        def fun(pos):
            h = template(pos)
            return y - max(0, h @ y / (h @ h)) * h

        fit = least_squares(
            fun, xy[coarse], bounds=(d["pair"][0] - 3.7, d["pair"][0] + 3.7)
        )
        off = fit.x - d["pair"][0]
        return m.on_sky(d, off)

    event = differences(d, t.p, t.t0, core, lo, hi)
    if len(event) < 2:
        raise ValueError("fewer than two usable events")
    im = np.stack([v[1] for v in event])
    imgs = im[:, mask] @ P
    y = imgs.mean(axis=0)
    scores = unit @ y
    order = np.argsort(-scores)
    best = order[0]
    sky = locate(y)
    alt = order[order != 0][0]
    altsky = m.on_sky(d, xy[alt] - xy[0])
    null = []
    for offset in np.r_[np.linspace(0.13, 0.42, 10), np.linspace(0.58, 0.87, 10)]:
        es = differences(d, t.p, t.t0 + offset * t.p, core, lo, hi)
        if len(es) >= 2:
            null.append(np.stack([v[1][mask] for v in es]).mean(axis=0) @ P @ unit.T)
    null = np.array(null)

    def signal(j):
        v = null[:, j]
        return float(
            (scores[j] - np.median(v))
            / max(0.001, 1.4826 * np.median(abs(v - np.median(v))))
        )

    out = dict(
        source_id=t.source_id,
        id=t.gaia_candidate_id,
        sector=s,
        events=len(event),
        wins=near.index[best],
        alternative=near.index[alt],
        ra_alt=float(near.iloc[alt].ra),
        dec_alt=float(near.iloc[alt].dec),
        east=sky[0],
        north=sky[1],
        off=np.linalg.norm(sky),
        dist_alt=np.linalg.norm(sky - altsky),
        a_e=altsky[0],
        a_n=altsky[1],
        rank_target=int(np.flatnonzero(order == 0)[0] + 1),
        target_score=scores[0],
        alt_score=scores[alt],
        snr=signal(best),
        depth=np.mean([v[2] for v in event]),
        reg_norm=np.linalg.norm(d["shift"]),
        targets=len(xy),
        camera=d["camera"],
        ccd=d["ccd"],
        nraw=d["n_raw"],
        ngood=len(d["t"]),
        input_hash=d["digest"],
        core=core,
        lo=lo,
        hi=hi,
    )
    dest = archive_path if archive_path is not None else R / t.source_id / f"fit-{s}-{core}.npz"
    np.savez_compressed(
        dest,
        image=im.mean(axis=0),
        images=im,
        cycles=[v[0] for v in event],
        pair=xy[[0, alt]],
        field_xy=xy,
        source_ids=np.array(near.index, str),
        projection=unit,
        scores=scores,
        per_event=imgs @ unit.T,
        null=null,
        fit=sky,
        camera=d["camera"],
        ccd=d["ccd"],
        mean_bkg=d["ref"],
        reg=d["shift"],
        mask=mask,
        prf=d["prf"],
        P=P,
        target_world=d["wcs"].all_pix2world(
            np.array([base, base + [1, 0], base + [0, 1]]), 0
        ),
    )
    return out


def wrap(item):
    t, s, path, core, lo, hi = item
    try:
        return process(item)
    except Exception as e:
        return dict(
            source_id=t.source_id, id=t.gaia_candidate_id, sector=s, error=repr(e)
        )


def run(file, tag, core, lo, hi, workers=2):
    from types import SimpleNamespace

    targets = pd.read_csv(file, dtype={"source_id": str})
    jobs = [
        (SimpleNamespace(**t), int(z.name.split("-")[1]), z, core, lo, hi)
        for t in targets.to_dict("records")
        for z in sorted((R / t["source_id"]).glob("sector-*-15.zip"))
    ]
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        fut = [pool.submit(wrap, j) for j in jobs]
        for f in as_completed(fut):
            row = f.result()
            rows.append(row)
            print(
                row["id"],
                row["sector"],
                row.get("events"),
                row.get("off"),
                row.get("wins"),
                row.get("snr"),
                row.get("error"),
                flush=True,
            )
            pd.DataFrame(rows).to_csv(R / f"{tag}.csv", index=False)


if __name__ == "__main__":
    run(R / sys.argv[1], sys.argv[2], *map(float, sys.argv[3:6]), workers=3)
