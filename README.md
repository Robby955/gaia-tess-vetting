# Which star dimmed? Gaia candidates in TESS pixels

Two TESS light curves show the same eclipses every **9.67 hours**. One is labeled **Gaia-TROI-00948 (TIC 41203815)**. The other belongs to a bright star eight arcseconds away, **TIC 41203817**. The light is missing from a third star: the known eclipsing binary **ZTF J193518.63+340641.6**.

![Two archived TESS apertures show the same eclipses. Gaia measures each source separately and places the deep eclipse on the fainter binary.](figures/gaia-troi-00948-two-apertures.png)

**What was known.** ATLAS recorded the period in 2018 with a dubious variability classification. ZTF classified the eclipsing binary in 2020. Published TESS tables later recorded the half-period under both bright target IDs and the full period under the second ID. Those TESS fits received selection scores of zero. We found no earlier public record explicitly assigning the short-period dip in the Gaia candidate’s aperture to the named ZTF binary. [Prior records and search scope](docs/gaia-troi-00948-prior-work.md)

**What the pixels show.** We used ZTF’s published eclipse time and period to predict the dips in TESS without adjusting the clock. Across **444 eclipse windows in eight sectors**, the missing light falls **0.83–1.75 arcseconds from the binary**, which is 28 arcseconds from the Gaia candidate. In Gaia’s resolved measurements, each bright star retains **99.97%** of its usual light near the predicted minimum. The binary retains **53.6%**. The Gaia candidate’s separate **11.84-day** signal remains open. [Sector-by-sector plot](figures/gaia-troi-00948-neighbor.png) · [Executed notebook](notebooks/gaia-troi-00948.ipynb) · [ZTF-timed sector measurements](sweep/gaia-troi-00948-ztf-clock.csv)

## Pick up a candidate

1. Open the [candidate queue](https://github.com/Robby955/gaia-tess-vetting/issues?q=is%3Aissue%20is%3Aopen%20label%3Acandidate). Comment on an unclaimed issue with the sector you’re taking. Each issue gives a target, an observation to check and the exact command to run. For a different target, pick a row in the [361-field survey](sweep/gaia-tess-screen.csv), search the issues for its ID and [open a candidate issue](https://github.com/Robby955/gaia-tess-vetting/issues/new?template=candidate.yml).
2. Install the analysis dependencies from the repo root. The reference environment uses Python 3.13.

   ```sh
   git clone https://github.com/Robby955/gaia-tess-vetting.git
   cd gaia-tess-vetting
   python3.13 -m venv .venv
   source .venv/bin/activate
   python -m pip install -r requirements.txt
   ```

3. Run the command from the issue. For example, this checks a later sector of **Gaia-TROI-00958** at a neighboring binary’s Gaia catalog period and eclipse epoch. It fetches one public TESS cutout, Gaia field positions and the camera calibration. No API key is needed.

   ```sh
   python sweep/check_candidate.py Gaia-TROI-00958 --sector 41 --binary 2084365293959963008
   ```

4. Attach `localization.png` and `fit.json` from the printed results directory to the issue. Report the sector, period, usable event count, offset and whether the result agrees with the earlier sector. An inconclusive sector is worth recording. If the best position changes between sectors or nearby stars cannot be separated, include that in the result.

Without `--binary`, the command searches the selected sector for a periodic dip, then fits its position in the pixels. Check half- and double-period alternatives before matching signals across sectors. A catalog source winning a single-sector fit is a lead for follow-up. The [00948 notebook](notebooks/gaia-troi-00948.ipynb) shows how to compare all sectors and check the stars’ individual Gaia light curves. To rerun it locally, install JupyterLab in the same environment with `python -m pip install jupyterlab` and run `jupyter lab notebooks/gaia-troi-00948.ipynb`.

## What the survey covers

Binnenfeld et al. report 155 TESS aperture detections among 362 retained Gaia candidates. They explicitly flag that an aperture dip alone cannot identify which star dimmed and encourage community follow-up. Their Figure 15 gives adopted TESS periods and epochs for six named examples. We checked [Gaia-TROI-01072](notebooks/gaia-troi-01072.ipynb) separately and recovered the named target in **all 28 sector fits** for the other five examples. [Original paper](https://arxiv.org/abs/2612.03385) · [Sector measurements](sweep/figure-screen.csv)

An independent first pass covered **358 of the 361 remaining fields**. TESScut returned no sectors for three. Most fields have only a one-sector screen. Membership of 00948 in the authors’ group of 155 is undetermined. The survey records a blend at the binary period and does not establish a contamination rate for the published detections. [Survey table](sweep/gaia-tess-screen.csv) · [Methods and full sweep replay](docs/sweep.md)

The public inputs are ESA Gaia DR3/DR4 astrometry and epoch photometry, NASA TESS full-frame images from MAST, and the SPOC pixel-response calibrations. [Gaia Archive](https://gea.esac.esa.int/archive/) · [TESScut](https://mast.stsci.edu/tesscut/) · [Camera calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/)
