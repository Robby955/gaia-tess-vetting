"""Localize one candidate's TESS dip in one sector using public archive data."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time

from download import R, dl, fetch_field, sectors
from quick import light, search, vet
from run import process


def binary_timing(target, source_id, catalog):
    match = catalog[
        (catalog.target_id == target.source_id) & (catalog.source_id == source_id)
    ]
    if len(match) != 1:
        raise ValueError(
            f"Binary {source_id} is absent from this field's 80-arcsecond catalog search"
        )
    binary = match.iloc[0]
    p_tcb = 1.0 / binary.frequency
    t0_tcb = (
        2455197.5 + binary.reference_time + binary.derived_primary_ecl_phase * p_tcb
    )
    t0 = Time(t0_tcb, format="jd", scale="tcb").tdb.jd - 2457000
    period = p_tcb * (1 - 1.550519768e-8)
    return period, t0, (0.062 * period, 0.191 * period, 0.295 * period)


def choose_blind_peak(target, data, flux, wcs):
    trials, _ = search(target, data, flux)
    accepted = []
    for method, period, epoch, duration in trials:
        if method != "TESS":
            continue
        fit = vet(data, wcs, period, epoch, duration, target)
        if fit is not None and fit["n"] >= 3 and np.isfinite(fit["snr"]):
            accepted.append(
                (fit["snr"], period, epoch, (fit["core"], fit["lo"], fit["hi"]))
            )
    if not accepted:
        raise ValueError(
            "No blind peak passed the event cuts in this sector. Record an inconclusive result."
        )
    _, period, epoch, windows = max(accepted, key=lambda row: row[0])
    return period, epoch, windows


def make_plot(result, archive, time, flux, dest):
    phase = ((time - result["epoch_btjd"]) / result["period_days"] + 0.5) % 1 - 0.5
    edges = np.linspace(-0.5, 0.5, 49)
    binned = [
        np.median(flux[m]) * 100 if np.any(m) else np.nan
        for a, b in zip(edges[:-1], edges[1:])
        for m in [(phase >= a) & (phase < b)]
    ]
    with np.load(archive) as data:
        image = data["image"]
        xy = data["field_xy"]
        candidate = xy[0]
        best = xy[list(data["source_ids"]).index(result["wins"])]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    left.plot((edges[:-1] + edges[1:]) / 2, binned, "o-", ms=3, color="#155e78")
    left.set(
        xlabel="Orbital phase", ylabel="Aperture flux change (%)", title="TESS aperture"
    )
    limit = max(np.nanpercentile(abs(image), 99), 1e-6)
    pixels = right.imshow(
        image,
        origin="lower",
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit,
        interpolation="nearest",
    )
    right.scatter(
        *candidate,
        marker="o",
        s=95,
        facecolors="none",
        edgecolors="black",
        label="Candidate",
    )
    right.scatter(*best, marker="x", s=65, color="#d69500", label="Best catalog fit")
    right.set(
        xlabel="Cutout x (pixels)",
        ylabel="Cutout y (pixels)",
        title="Mean light lost at eclipse",
    )
    right.legend(fontsize=8, loc="upper right")
    fig.colorbar(pixels, ax=right, shrink=0.75, label="Electrons / second")
    fig.suptitle(
        f"{result['id']}   /   Sector {result['sector']}   /   {result['period_days']:.6f} d"
    )
    fig.savefig(dest, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "candidate", help="Gaia-TROI candidate name from the survey CSV"
    )
    parser.add_argument("--sector", type=int, required=True)
    parser.add_argument(
        "--binary",
        metavar="GAIA_SOURCE_ID",
        help="Use a neighboring Gaia binary's catalog ephemeris; default searches the sector independently",
    )
    args = parser.parse_args()
    parents = pd.read_csv(R / "parent.csv", dtype={"source_id": str})
    row = parents[parents.gaia_candidate_id == args.candidate]
    if len(row) != 1:
        parser.error(f"Unknown or ambiguous candidate {args.candidate}")
    target = SimpleNamespace(**row.iloc[0].to_dict())
    available = sorted(set(sectors(target)))
    if args.sector not in available:
        parser.error(
            f"Sector {args.sector} unavailable for {args.candidate}. Available sectors: {available}"
        )
    timing = None
    if args.binary:
        catalog = pd.read_csv(
            R / "eb-neighbors.csv", dtype={"source_id": str, "target_id": str}
        )
        timing = binary_timing(target, args.binary, catalog)
    path = dl(target, args.sector, n=15)
    data, flux, wcs = light(target, path)
    if timing is None:
        timing = choose_blind_peak(target, data, flux, wcs)
    # Release the screening pixel cube before loading calibrated images for the fit.
    time = data["t"]
    del data
    target.p, target.t0, windows = timing
    fetch_field(target)
    destination = (
        R.parent
        / "results"
        / target.gaia_candidate_id
        / f"sector-{args.sector}"
        / (args.binary or "blind")
    )
    destination.mkdir(parents=True, exist_ok=True)
    archive = destination / "difference.npz"
    result = process((target, args.sector, path, *windows), archive_path=archive)
    result.update(
        period_days=target.p,
        epoch_btjd=target.t0,
        timing_source="Gaia DR4 cataloged binary"
        if args.binary
        else "TESS sector blind search",
        timing_source_id=args.binary,
    )
    make_plot(result, archive, time, flux, destination / "localization.png")
    (destination / "fit.json").write_text(
        json.dumps(
            result,
            indent=2,
            allow_nan=False,
            default=lambda v: v.item() if isinstance(v, np.generic) else str(v),
        )
        + "\n"
    )
    print(
        f"{result['events']} usable events; offset from candidate {result['off']:.2f} arcsec; best catalog position {result['wins']}"
    )
    print(destination.relative_to(R.parent))


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
