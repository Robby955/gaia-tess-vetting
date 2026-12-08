from pathlib import Path
import numpy as np, pandas as pd, requests, time, io
from astropy_healpix import HEALPix
import astropy.units as u
from concurrent.futures import ThreadPoolExecutor, as_completed
from download import R

hp = HEALPix(nside=4096, order="nested")
t = pd.read_csv(R / "parent.csv", dtype={"source_id": str}).query(
    'source_id!="4322678498023745792"'
)
cells = set()
for v in t.itertuples():
    cells.update(
        hp.cone_search_lonlat(v.ra * u.deg, v.dec * u.deg, 80 * u.arcsec).tolist()
    )
segments = []
for k in sorted(cells):
    if segments and segments[-1][1] == k:
        segments[-1][1] += 1
    else:
        segments.append([k, k + 1])


def tap(q):
    for retry in range(3):
        try:
            r = requests.post(
                "https://gea.esac.esa.int/tap-server/tap/sync",
                data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
                timeout=90,
            )
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        except Exception as e:
            if retry == 2:
                raise
            time.sleep(1 + retry)


def one(batch):
    cond = " OR ".join(
        f"(source_id BETWEEN {a << 35} AND {(b << 35) - 1})" for a, b in batch
    )
    return tap(
        "SELECT source_id,frequency,frequency_error,reference_time,derived_primary_ecl_phase,derived_primary_ecl_depth,derived_primary_ecl_duration,derived_secondary_ecl_phase,derived_secondary_ecl_depth,global_ranking,g_median FROM gaiadr4.vari_eclipsing_binary WHERE "
        + cond
    )


if __name__ == "__main__":
    print(len(cells), len(segments), flush=True)
    tables = []
    with ThreadPoolExecutor(4) as pool:
        for f in as_completed(
            [
                pool.submit(one, segments[i : i + 24])
                for i in range(0, len(segments), 24)
            ]
        ):
            tables.append(f.result())
    e = pd.concat(tables, ignore_index=True).drop_duplicates("source_id")
    print("found", len(e), flush=True)
    pos = []
    for i in range(0, len(e), 150):
        ids = ",".join(e.source_id.iloc[i : i + 150])
        pos.append(
            tap(
                "SELECT source_id,ra,dec FROM gaiadr4.all_source_astrometry WHERE source_id IN ("
                + ids
                + ")"
            )
        )
    e = e.merge(pd.concat(pos), on="source_id", validate="one_to_one")
    matches = []
    for v in t.itertuples():
        rd = e.copy()
        rd["east"] = (rd.ra - v.ra) * np.cos(np.deg2rad(v.dec)) * 3600
        rd["north"] = (rd.dec - v.dec) * 3600
        rd["separation"] = np.hypot(rd.east, rd.north)
        rd = rd[(rd.separation < 80) & (rd.source_id != v.source_id)].copy()
        rd["target_id"] = v.source_id
        rd["target_name"] = v.gaia_candidate_id
        rd["gaia_period"] = v.transit_period
        matches.append(rd)
    matches = pd.concat(matches, ignore_index=True).sort_values("separation")
    matches.to_csv(R / "eb-neighbors.csv", index=False)
    print(
        "nearby EBs",
        len(matches),
        "distinct fields",
        matches.target_id.nunique(),
        flush=True,
    )
