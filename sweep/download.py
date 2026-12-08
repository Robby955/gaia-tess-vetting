import pandas as pd, requests, sys, time, json, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

R = Path(__file__).resolve().parent


def fetch(path, url, params, validate):
    if path.exists():
        return
    for attempt in range(3):
        try:
            r = requests.get(url, params=params, timeout=(12, 160))
            r.raise_for_status()
            validate(r)
            tmp = path.with_suffix(".partial" + path.suffix)
            tmp.write_bytes(r.content)
            tmp.replace(path)
            return
        except (requests.RequestException, ValueError, zipfile.BadZipFile) as exc:
            if attempt == 2:
                raise
            time.sleep(3 + 4 * attempt)


def sectors(t):
    d = R / t.source_id
    d.mkdir(exist_ok=True)
    fetch(
        d / "sectors.json",
        "https://mast.stsci.edu/tesscut/api/v0.1/sector",
        dict(ra=t.ra, dec=t.dec),
        lambda r: r.json()["results"],
    )
    return [
        int(v["sector"])
        for v in json.loads((d / "sectors.json").read_text())["results"]
    ]


def fzip(r):
    if r.content[:2] != b"PK":
        raise ValueError(r.text[:240])


def dl(t, s, n=15):
    path = R / t.source_id / f"sector-{s}-{n}.zip"
    fetch(
        path,
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        dict(ra=t.ra, dec=t.dec, x=n, y=n, units="px", sector=s),
        fzip,
    )
    return path


def fetch_field(t):
    d = R / t.source_id
    q = f"SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({t.ra},{t.dec},0.075)) AND phot_g_mean_mag<20.5 ORDER BY phot_g_mean_mag"
    fetch(
        d / "field.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        lambda r: (
            r.raise_for_status()
            if r.content.startswith(b"source_id")
            else (_ for _ in ()).throw(ValueError(r.text[:90]))
        ),
    )


if __name__ == "__main__":
    targets = pd.read_csv(R / "fig.csv", dtype={"source_id": str}).iloc[1:]
    jobs = []
    with ThreadPoolExecutor(3) as pool:
        for t in targets.itertuples():
            ss = sectors(t)
            print(t.source_id, ss, flush=True)
            jobs.append(pool.submit(fetch_field, t))
            for s in ss:
                jobs.append(pool.submit(dl, t, s))
        for f in as_completed(jobs):
            try:
                print(f.result(), flush=True)
            except Exception as e:
                print(type(e), e, flush=True)
