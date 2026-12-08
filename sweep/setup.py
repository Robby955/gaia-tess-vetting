from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests, pandas as pd, re, io, json, time

R = Path(__file__).resolve().parent


def tap(q, file):
    r = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        timeout=100,
    )
    r.raise_for_status()
    if r.content.lstrip()[:1] == b"<":
        raise ValueError(r.content[:500])
    (R / file).write_bytes(r.content)
    return pd.read_csv(io.BytesIO(r.content), dtype={"source_id": str})


paper = (R.parent / "paper.tex").read_text()
f = paper.split(r"\label{fig:tess_examples}")[0].split("In panel order")[-1]
fig = pd.DataFrame(
    [
        (i, float(p), float(t))
        for i, (p, t) in zip(
            re.findall(r"\b\d{15,19}\b", f), re.findall(r"\$\(([\d.]+),([\d.]+)\)\$", f)
        )
    ],
    columns=["source_id", "p", "t0"],
)
assert len(fig) == 6
q = """SELECT t.source_id,a.ra,a.dec,t.transit_period,t.transit_reference_time,t.transit_duration,t.transit_depth,c.gaia_candidate_id,c.comments
FROM gaiadr4.vari_planetary_transit AS t JOIN gaiadr4.all_source_astrometry AS a ON t.source_id=a.source_id LEFT OUTER JOIN gaiadr4.gaia_exoplanet_candidates AS c ON t.source_id=c.source_id"""
all_sources = tap(q, "transit.csv")
print(
    "catalog",
    len(all_sources),
    all_sources.comments.value_counts(dropna=False).head(15),
    flush=True,
)
append = paper.split(
    r"\section{Known-planet reference group and previously reported hosts}"
)[1]
previous = set(re.findall(r"\d+\s*&\s*(\d{13,19})\s*&", append))
parent = all_sources[~all_sources.source_id.isin(previous)].copy()
print("parent", len(parent), "excluded list", len(previous), flush=True)
parent.to_csv(R / "parent.csv", index=False)
assert len(parent) == parent.source_id.nunique() == 362
a = fig.merge(parent, on="source_id", validate="one_to_one")
print(a, flush=True)
a.to_csv(R / "fig.csv", index=False)
