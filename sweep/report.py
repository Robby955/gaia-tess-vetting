"""Build one row per independently screened parent candidate and a long-form peak table."""

import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
IDS = {"source_id": str, "target_id": str, "wins": str}


def load_csv(name):
    return pd.read_csv(ROOT / name, dtype=IDS)


def make_report():
    candidates = load_csv("parent.csv").query("source_id != '4322678498023745792'")
    fig = load_csv("fig.csv").set_index("source_id")
    eb = load_csv("eb-neighbors.csv")
    follow_files = [
        "figure-screen.csv",
        "gaia-fit.csv",
        "other-fit.csv",
        "eb948-fit.csv",
        "eb1233-fit.csv",
    ]
    follow = pd.concat(
        [load_csv(name).assign(check=name) for name in follow_files], ignore_index=True
    )
    blend = {}
    for name in ["eb948.csv", "eb1233.csv"]:
        row = load_csv(name).iloc[0]
        neighbor = eb[eb.target_id == row.source_id].sort_values("separation").iloc[0]
        assert np.isclose(row.p, 1 / neighbor.frequency)
        blend[row.source_id] = (row.p, neighbor.source_id)
    records = []
    all_peaks = []
    for t in candidates.itertuples():
        folder = ROOT / t.source_id
        quick = json.loads((folder / "quick.json").read_text())
        sectors = sorted(
            {
                int(v["sector"])
                for v in json.loads((folder / "sectors.json").read_text())["results"]
            }
        )
        peaks = quick["rows"]
        all_peaks.extend(peaks)
        searched = quick["status"] == "searched"
        assert searched or quick["status"] == "no coverage"
        sector = quick.get("discovery_sector") or (
            sectors[0] if sectors and searched else None
        )
        assert all(v["sector"] == sector for v in peaks)
        blind = sorted(
            (v for v in peaks if v["method"] == "TESS" and v["n"] >= 3),
            key=lambda v: -v["snr"],
        )
        followed = follow[(follow.source_id == t.source_id) & (follow.events.notna())]
        if t.source_id in fig.index:
            conclusion = "Published TESS timing favors the candidate"
            period = fig.loc[t.source_id, "p"]
            assigned = t.source_id
        elif t.source_id in blend:
            conclusion = "Independent off-target eclipse at a distinct binary period"
            period, assigned = blend[t.source_id]
        elif t.gaia_candidate_id == "Gaia-TROI-01170":
            conclusion = "Usable sectors favor the candidate at the Gaia period"
            period = t.transit_period
            assigned = t.source_id
        elif len(followed):
            conclusion = "Inconclusive follow-up at the Gaia period"
            period = t.transit_period
            assigned = None
        elif searched:
            conclusion = "First-pass screen only"
            period = None
            assigned = None
        else:
            conclusion = "No sector returned by TESScut"
            period = None
            assigned = None
        records.append(
            dict(
                candidate=t.gaia_candidate_id,
                gaia_source_id=t.source_id,
                ra_deg=t.ra,
                dec_deg=t.dec,
                gaia_period_d=t.transit_period,
                published_155_membership="Named in Figure 15"
                if t.source_id in fig.index
                else "Undetermined",
                tess_sectors=" ".join(map(str, sectors)),
                screen_sector=sector,
                screen_status=quick["status"],
                peaks_passing_first_pass=len(peaks),
                nearby_catalog_binaries_within_80arcsec=int(
                    (eb.target_id == t.source_id).sum()
                ),
                first_pass_blind_period_d=blind[0]["p"] if blind else None,
                first_pass_blind_offset_arcsec=blind[0]["off"] if blind else None,
                followup_result=conclusion,
                followup_period_d=period,
                likely_source_at_followup_period=assigned,
                fitted_sectors=" ".join(map(str, sorted(followed.sector.unique()))),
                fitted_events=int(followed.events.sum()) if len(followed) else None,
                smallest_sector_offset_arcsec=followed.off.min(),
                largest_sector_offset_arcsec=followed.off.max(),
            )
        )
    result = pd.DataFrame(records).sort_values("candidate")
    assert len(result) == result.gaia_source_id.nunique() == 361
    assert len(follow[follow.check == "figure-screen.csv"]) == 28
    assert (
        follow.loc[follow.check == "figure-screen.csv", "wins"]
        == follow.loc[follow.check == "figure-screen.csv", "source_id"]
    ).all()
    return result, pd.DataFrame(all_peaks)


if __name__ == "__main__":
    result, peaks = make_report()
    result.to_csv(ROOT / "gaia-tess-screen.csv", index=False)
    peaks.to_csv(ROOT / "screen-peaks.csv", index=False)
    print(result.screen_status.value_counts())
    print(result.followup_result.value_counts())
