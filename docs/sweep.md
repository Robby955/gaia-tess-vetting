# Gaia–TESS field screen

The survey table covers all 361 retained Gaia candidates remaining after the original Gaia-TROI-01072 check. MAST returned sectors for 358. The 3 empty responses are preserved. Four fields required a later sector because the first cutout had insufficient usable pixels. These counts apply to this archive query. The public paper gives six TESS ephemerides among 155 aperture detections. Membership for the rest is undetermined.

## Inspect the results

* `sweep/gaia-tess-screen.csv` has one row per field. Read source ID columns as text to preserve 64-bit integer precision. The first-pass period is the blind peak with the largest event amplitude divided by its event-to-event standard error among qualifying peaks with at least three usable events. That ranking statistic is exploratory.
* `sweep/screen-peaks.csv` includes candidate-specific and independently found timing tests passing the initial event cuts. It contains multiple rows for some stars, including orbital harmonics. Empty fields and fields without peaks remain in the parent CSV.
* `sweep/figure-screen.csv` contains all 28 catalog-position fits at the paper’s timings for its five remaining named examples. Column `wins` is the best catalog position under the difference-image model. Columns `east`, `north` and `off` are the continuous fit's angular offsets from the target in arcseconds. The `input_hash` is a SHA-256 of the FITS TIME, FLUX and QUALITY arrays.
* `eb948-fit.csv` and `eb1233-fit.csv` inside `sweep/` give the two binary-period follow-ups. `gaia948-fit.csv` is the inconclusive separate check at the 11.84-day Gaia transit period. The other fit tables document additional Gaia-period leads. Failed or sparsely sampled sectors are marked explicitly in the fit tables. The per-sector sampling statistic named `snr` in the detailed fit tables compares the score with off-phase stacks. It is descriptive, especially for a continuously variable binary.
* `eb-neighbors.csv` contains cataloged Gaia binaries within 80 arcseconds of a different candidate source. Angular proximity alone does not assign host status.

All compact sector responses, screening results and analysis scripts are included. The large pixel cutouts are retrieved from MAST on demand. The [00948 notebook](../notebooks/gaia-troi-00948.ipynb) provides a complete reproduction of the strongest case. It converts the Gaia period's clock rate as well as its epoch to TDB, and gives block-bootstrap intervals. For this case the two fits differ by less than 0.02 arcseconds.

## Rebuild the survey table offline

With the packages in `requirements.txt` installed, run the following command from the repository root.

```sh
python sweep/report.py
```

## Repeat the public archive analysis

The parent table is supplied. To reconstruct it from scratch, download the primary paper's versioned TeX source from https://arxiv.org/src/2612.03385v1, extract `aa62746-26.tex` as `paper.tex` in the repository root, then run `python sweep/setup.py`. It joins Gaia DR4 planetary transit and position tables and removes the appendix source IDs. The resulting 362 unique sources include the previously analyzed 01072. Obtain Gaia and TESS products through the included scripts. The sector fetch can require multiple gigabytes.

For a fresh pixel screen, use a second working copy containing the scripts, `parent.csv`, and `fig.csv`, with no previously saved per-source outputs. Run in the order shown.

```sh
python sweep/parent_fetch.py
python sweep/quick.py
python sweep/recover.py
python sweep/ebsearch.py
python sweep/download.py
```

The fast search uses the first usable available sector, a radius of 1.6 pixels, and 30-minute binned photometry. Box least squares tests 0.5 d up to the smaller of 15 d and 55% of the sector baseline. Four peaks separated in frequency, the Gaia transit ephemeris, and a local epoch trial at the Gaia period are tested where sampling permits. Events need a center and baseline on both sides. A Gaussian fit estimates the position of lost light for initial triage. A sector with noise, unrelated variability, half-period harmonics, or a different eclipse depth can produce competing peaks. Longer-period signals can be missed. Only the selected fields have camera-calibrated multi-sector tests.

The following subset reproduces the primary binary follow-up from a fresh screen. The other public timing parameters and event windows are recorded in their associated CSVs. The sample is selected for follow-up, so counts cannot be turned into a population contamination fraction.

```sh
python sweep/follow_download.py Gaia-TROI-00948
python sweep/refine.py eb948.csv Gaia-TROI-00948:eb
python sweep/run.py eb948.csv eb948-fit .025 .077 .119
```

For the published examples, create a copy of `fig.csv` with the previously analyzed first row (01072) omitted, retaining the header, then pass its filename to `run.py` with windows `.038 .13 .26`. The runner processes 15×15 cutouts. The primary public inputs are the [Gaia DR4 paper](https://arxiv.org/abs/2612.03385), [ESA Gaia Archive](https://gea.esac.esa.int/archive/), [MAST TESScut](https://mast.stsci.edu/tesscut/) and [SPOC camera calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/).
