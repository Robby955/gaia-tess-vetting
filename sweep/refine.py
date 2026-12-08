import sys, json
import numpy as np, pandas as pd
from types import SimpleNamespace
from astropy.timeseries import BoxLeastSquares
from astropy.time import Time
from quick import light, R
from concurrent.futures import ProcessPoolExecutor


def refine(row, tag):
    t = SimpleNamespace(**row)
    root = R / t.source_id
    ss = sorted(
        set(
            int(r["sector"])
            for r in json.loads((root / "sectors.json").read_text())["results"]
        )
    )
    ss = [s for s in ss if (root / f"sector-{s}-15.zip").exists()]
    assert len(ss) >= 2
    train = ss[:-2] if len(ss) >= 5 else ss[:-1]
    hold = ss[len(train) :]
    paths = [root / f"sector-{s}-15.zip" for s in train]
    if tag == "gaia":
        p = t.transit_period
        ep = (
            Time(t.transit_reference_time + 2455197.5, format="jd", scale="tcb").tdb.jd
            - 2457000
        )
        dur = float(np.clip(t.transit_duration, 0.05, 0.16))
    elif tag == "eb":
        matches = pd.read_csv(
            R / "eb-neighbors.csv", dtype={"source_id": str, "target_id": str}
        )
        e = matches[matches.target_id == t.source_id].sort_values("separation").iloc[0]
        p = 1 / e.frequency
        ep = (
            Time(
                e.reference_time + e.derived_primary_ecl_phase * p + 2455197.5,
                format="jd",
                scale="tcb",
            ).tdb.jd
            - 2457000
        )
        dur = float(np.clip(e.derived_primary_ecl_duration * p, 0.04, 0.16))
    else:
        quick = json.loads((root / "quick.json").read_text())["rows"]
        cand = max(
            [r for r in quick if r["method"] == "TESS" and r["n"] >= 3],
            key=lambda r: r["snr"],
        )
        p0 = cand["p"]
        xs = []
        ys = []
        for f in paths:
            d, flux, _ = light(t, f)
            time = d["t"]
            bins = np.floor((time - time[0]) * 48).astype(int)
            n = np.bincount(bins)
            ok = n > 0
            xs.extend(np.bincount(bins, weights=time)[ok] / n[ok])
            ys.extend(np.bincount(bins, weights=flux)[ok] / n[ok])
        x = np.array(xs)
        y = np.array(ys)
        bls = BoxLeastSquares(x, y)
        width = max(0.008 * p0, 0.008 * p0 * p0)
        step = 0.009 * p0 / (x.max() - x.min())
        grid = np.linspace(p0 - width, p0 + width, int(np.ceil(2 * width / step)) + 1)
        out = bls.power(grid, [0.045, 0.065, 0.09, 0.13, 0.17], oversample=8)
        i = np.argmax(out.power)
        p, ep, dur = out.period[i], out.transit_time[i], out.duration[i]
    row.update(
        p=p,
        t0=ep,
        duration=dur,
        train=" ".join(map(str, train)),
        hold=" ".join(map(str, hold)),
        timing=tag,
    )
    print(t.gaia_candidate_id, tag, p, ep, dur, train, hold, flush=True)
    return row


if __name__ == "__main__":
    a = pd.read_csv(R / "parent.csv", dtype={"source_id": str})
    rows = []
    for spec in sys.argv[2:]:
        id, tag = spec.split(":")
        rows.append(refine(a[a.gaia_candidate_id == id].iloc[0].to_dict(), tag))
    pd.DataFrame(rows).to_csv(R / sys.argv[1], index=False)
