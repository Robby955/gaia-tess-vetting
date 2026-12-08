from download import *
import random
from types import SimpleNamespace

parent = pd.read_csv(R / "parent.csv", dtype={"source_id": str}).query(
    'source_id!="4322678498023745792"'
)


def run_one(t):
    try:
        ss = sorted(set(sectors(t)))
        if not ss:
            return t.source_id, 0, "no sectors"
        if (R / t.source_id / f"sector-{ss[0]}-15.zip").exists():
            return t.source_id, ss[0], "existing 15px"
        dl(t, ss[0], n=9)
        return t.source_id, ss[0], "ok"
    except Exception as e:
        return t.source_id, 0, repr(e)


if __name__ == "__main__":
    targets = [
        SimpleNamespace(**r)
        for r in parent.sample(frac=1, random_state=154).to_dict("records")
    ]
    with ThreadPoolExecutor(4) as pool:
        fs = [pool.submit(run_one, t) for t in targets]
        res = []
        for f in as_completed(fs):
            res.append(f.result())
            print(len(res), *res[-1], flush=True)
            pd.DataFrame(res, columns=["source_id", "sector", "status"]).to_csv(
                R / "parent-fetch.csv", index=False
            )
