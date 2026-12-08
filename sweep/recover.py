from quick import process, R
from download import dl, sectors
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import pandas as pd, json


def recover(t):
    path = R / t.source_id / "quick.json"
    if not path.exists():
        return
    data = json.loads(path.read_text())
    if data["status"] in ["searched", "no coverage"]:
        return
    errors = {}
    ss = sorted(set(sectors(t)))
    for s in ss[1:]:
        try:
            dl(t, s, n=9)
            result = process(t, s)
            if result and result["status"] == "searched":
                result.update(first_sector_error=data["status"])
                path.write_text(json.dumps(result))
                print("recovered", t.gaia_candidate_id, s, flush=True)
                return
        except Exception as e:
            errors[s] = repr(e)
    print(t.gaia_candidate_id, errors, flush=True)


ts = pd.read_csv(R / "parent.csv", dtype={"source_id": str})
with ThreadPoolExecutor(3) as pool:
    list(pool.map(recover, [SimpleNamespace(**r) for r in ts.to_dict("records")]))
