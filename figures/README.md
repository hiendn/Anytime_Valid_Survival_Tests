# Reproducing the eight manuscript figures

The eight PDFs included by the current combined manuscript are preserved canonical Matplotlib assets. Their SHA-256 hashes are recorded in `FIGURE_SOURCES.json`; they are not the older R renderings. Editable Python and base-R routes reproduce the saved numerical results into separate output directories. They do not rerun simulations or recompute clinical evidence.

## Python route

From the project root:

```sh
python3 Reproduce_Figures.py --output build/figures-python
python3 figures/verify_figure_sources.py --mode python --output-dir build/figures-python --output build/figures-python/verification.json
```

The direct entry point is equivalent:

```sh
python3 figures/reproduce_figures.py --output build/figures-python
```

To render one or more figures, pass their basenames after `--figures`:

```sh
python3 Reproduce_Figures.py --figures cav_evidence62 psa_evidence63 --output build/clinical-python
```

Rendering requires NumPy, pandas and Matplotlib. The repository's Python requirements include them. The renderer works from any working directory when its script path is supplied. It refuses to use the canonical `figures/` directory as its output directory. Each run writes `PYTHON_FIGURE_INVENTORY.json` with source, data and output hashes and the rendering route for each selected figure. The verifier's full-figure mode expects all eight outputs.

The drawing statements for the four primary comparisons, pilot plot, CAV and PsA were recovered from the archived computation programs. They are retained in `reproduce_figures.py`, with input/output handling refactored to use the compact CSVs. Exact original plotting excerpts, original file hashes and line ranges are provided in `original_plot_sources/` and `FIGURE_SOURCES.json`. Only the plotting statements are executed; the original scripts' other computations are not invoked.

The original Python plot source for `gs_calibration61` was not recovered. Its Python function is an explicitly labelled reconstruction from the frozen data, preserving the panel meanings, five procedures, sample-size grid, power and capped-duration metrics and their separate Monte Carlo errors. It does not claim to recreate the canonical graphic's exact layout.

## R route

All seven existing R entry points and their original four compact CSV files are retained. `psa_evidence63.R` adds the eighth figure through the shared `figure_helpers.R`. These scripts need only base R.

```sh
Rscript --vanilla Reproduce_Figures.R --output build/figures-r
python3 figures/verify_figure_sources.py --mode r --output-dir build/figures-r --output build/figures-r/verification.json
```

For the clinical figures or a single figure:

```sh
Rscript --vanilla Clinical_Figures.R --output build/clinical-r
Rscript --vanilla figures/psa_evidence63.R --output build/psa-r
```

Every R script writes a PDF and a source/helper/data/output inventory CSV. The all-figure command also writes an aggregate `FIGURE_INVENTORY.csv`. On 2 December 2026 all R entry points, including `Reproduce_Figures.R` and `Current_Figures.R`, were run with R 4.4.0, and the R-mode and canonical-mode verifications passed with all six frozen sources present. The Python route was executed for all eight figures.

The existing optional R flag `--update-manuscript` remains available for deliberately adopting an alternative rendering. It replaces the canonical PDFs, so the pinned canonical hash check will then fail until a new canonical package is recorded. The default commands leave the included manuscript figures untouched.

## Figures in the December 2026 combined manuscript

The current manuscript, *Observation design for anytime-valid survival comparisons*, includes three figures. All three are now rendered in base R; the committed renderings are in `figures/current_manuscript/`, each with an inventory CSV of source, helper, data and output hashes.

| PDF basename | R source | Compact CSV | What it shows |
| --- | --- | --- | --- |
| `coefficient_operating_characteristics` | `coefficient_operating_characteristics.R` | `coefficient_operating_characteristics.csv` | Power and mean capped duration (years) of the Growth (`E_growth`) and Deadline (`E_power`) coefficients under exact and annual observation, S1 and S2, level 0.05; 80 plotted values |
| `cav_evidence62` | `cav_evidence62.R` (unchanged) | `cav_evidence.csv` | Descriptive CAV evidence paths at q=0.25 with descriptive reference 20 |
| `psa_descriptive_focus` | `psa_descriptive_focus.R` | `psa_evidence.csv` | The same q=6 PsA paths as `psa_evidence63`, drawn without a reference line; vertical axis "Likelihood-ratio path" |

To regenerate them:

```sh
Rscript --vanilla Current_Figures.R --output build/current-figures
```

Run R in a UTF-8 locale (for example `LC_ALL=en_US.UTF-8`) to print the en dash in the PsA legend label LR–GT; in a C locale the label falls back to LR-GT. `coefficient_operating_characteristics.csv` holds the 40 Alternative, alpha=0.05 rows for `E_growth` and `E_power` copied exactly from `revision/round62/simulations/results/summary.csv` (recorded in `data/DATA_MANIFEST.json`); its power and mean capped duration values agree with the manuscript's coefficient tables at their printed precision. The earlier Matplotlib versions of these three figures were checked against the same data: the plotted coordinates of the coefficient and PsA figures fit these CSV values to within 0.01 pt.

The eight-figure pipeline above, its canonical Matplotlib PDFs and `Reproduce_Figures.R` are unchanged.

## What each figure displays

| PDF basename | Compact CSV | Horizontal axis | Vertical axis and series | Values |
| --- | --- | --- | --- | --- |
| `power_comparison_alpha005` | `primary_comparison.csv` | Total sample size, logarithmic scale | Held-out power at alpha=0.05; growth-selected E, power-selected E, calibrated GS, terminal score | 80 estimates, each with one MCSE |
| `power_comparison_alpha0025` | `primary_comparison.csv` | Total sample size, logarithmic scale | Same procedures at alpha=0.025 | 80 estimates, each with one MCSE |
| `null_comparison_alpha005` | `primary_comparison.csv` | Total sample size, logarithmic scale | Null crossing probability at alpha=0.05; both selected E procedures and GS | 60 estimates, each with one MCSE |
| `null_comparison_alpha0025` | `primary_comparison.csv` | Total sample size, logarithmic scale | Same null comparison at alpha=0.025 | 60 estimates, each with one MCSE |
| `pilot_power_vs_eta62` | `pilot_curves.csv` | Tilt magnitude abs(eta) | Pilot crossing probability at alpha=0.05; exact/annual interval curves and growth/power selections | 400 curve points and 16 markers |
| `cav_evidence62` | `cav_evidence.csv` | Aligned follow-up since transplantation, in years | Descriptive evidence on a logarithmic scale; LR, GB, PP, FH, GT, LR--GT; q=0.25 | 306 saved values, 51 per profile |
| `psa_evidence63` | `psa_evidence.csv` | Aligned follow-up in stored time units | Same six descriptive profiles on a logarithmic scale; q=6 | 24 saved values, 4 per profile |
| `gs_calibration61` | `gs_calibration.csv` | Total sample size, logarithmic scale | Power and mean capped duration in years; E every release, E annual, calibrated GS, OBF(1.96), fixed endpoint | 100 power and 100 duration values, each with the appropriate MCSE |

The primary plots have S1/S2 rows and exact/annual interval columns. The pilot panels have S1/S2 rows and n=100/200 columns, sharing one y scale. The GS plot has interval/exact columns; its rows are S1 power, S1 duration, S2 power and S2 duration. Duration means include nonrejections at the planned horizon, eight years for S1 and ten for S2. Their bars use `mean_capped_stop_mcse`, not the power MCSE.

Clinical steps occur after all comparisons at a release have been processed. `look_time` is the release time, not the comparison index J. Both clinical paths start at one and use right-continuous steps and descriptive reference 20. LR--GT is the arithmetic average of the complete LR and GT evidence paths. The PsA releases are 6, 12, 18 and 24 in the stored scale; no conversion to years is made.

## Verification and provenance

To verify the canonical files:

```sh
python3 figures/verify_figure_sources.py --mode canonical --output-dir figures --output build/canonical-figure-verification.json
```

`--mode auto`, the default, distinguishes canonical inventories, Python inventories and R inventories. An R-producer assertion is applied only in R mode. Canonical mode instead checks the pinned canonical SHA-256 hashes and Matplotlib producer. Thus a valid canonical PDF is not rejected merely because it was not generated by R.

The six compact data files contain 1,190 rows and 10,542 fields. Their fields are copied exactly from the corresponding frozen source CSVs, with no rounding. `data/DATA_MANIFEST.json` records each selection, column list and full-file hash. The verifier checks source comparisons whenever the source files are present under `revision/`; `--require-frozen-sources` makes all five required. A separate archive can be selected with `--archive-root DIRECTORY`, where the directory contains `round61`, `round62` and `round63`.

The verifier also checks probabilities against rejection counts, binomial MCSEs, the pilot grid and its 16 markers, capped durations, equality of the two interval E curves, clinical release ordering, log evidence, and complete-process arithmetic mixtures. Exact input agreement and a valid renderer inventory are distinct from PDF byte identity.

`REPRODUCTION_CHECK.json` records the bounded plotting check performed with Matplotlib 3.10.8. Seven generated PDFs are pixel-identical to their canonical counterparts at 144 dpi; their PDF bytes differ. The GS reconstruction has a different layout. A separate inspection of the canonical GS vector graphics verifies 180 visible centre points and 180 error bars against the frozen values to less than 0.00015 PDF point. The 20 remaining E-annual values coincide exactly with the corresponding interval E-every-release values and are not separately drawn in the canonical graphic.

The optional graphical check uses PyMuPDF and NumPy:

```sh
python3 figures/check_rendering.py --generated-dir build/figures-python --output build/figures-python/rendering-check.json
```

This graphical inspection is additional to the standard-library source/data verifier. Raster equality can depend on plotting and rendering versions. The checked-in canonical hashes remain the test of exact artifact identity. No Monte Carlo computation was run for this figure integration.
