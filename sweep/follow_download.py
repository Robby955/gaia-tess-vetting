from download import *
from types import SimpleNamespace

a = pd.read_csv(R / "parent.csv", dtype={"source_id": str})
ids = set(sys.argv[1:])
jobs = []
with ThreadPoolExecutor(3) as pool:
    for row in a[a.gaia_candidate_id.isin(ids)].to_dict("records"):
        t = SimpleNamespace(**row)
        ss = sectors(t)
        jobs.append(pool.submit(fetch_field, t))
        for s in ss:
            jobs.append(pool.submit(dl, t, s))
    for f in as_completed(jobs):
        try:
            print(f.result(), flush=True)
        except Exception as e:
            print(repr(e), flush=True)
