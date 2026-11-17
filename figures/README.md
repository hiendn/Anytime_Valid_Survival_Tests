# Manuscript figures generated in R

Every included figure has an R file with the same basename. All seven PDFs are drawn with base R from four small, full-precision CSV inputs in `data/`. The sources do not need the large simulation archive, a Python installation, or an R plotting package. `figure_helpers.R` is the shared drawing implementation used by the individual scripts and both root-level figure commands.

From the manuscript project root, regenerate all seven into a separate build directory:

```sh
Rscript --vanilla Reproduce_Figures.R --output build/figures
```

To regenerate one figure:

```sh
Rscript --vanilla figures/cav_evidence62.R --output build/figures
```

Each script can be run from another working directory by supplying its absolute path. Paths containing spaces are supported. Each command writes the PDF and an adjacent inventory CSV binding it to the R source, shared helper and input data. The all-figure command also writes `FIGURE_INVENTORY.csv`.

The default command leaves the included manuscript PDFs untouched. To regenerate and replace the actual included PDFs, use:

```sh
Rscript --vanilla Reproduce_Figures.R --output build/figures --update-manuscript
```

This copies the seven generated PDFs into `figures/` after every plot succeeds. The individual figure scripts and `Clinical_Figures.R` also support `--update-manuscript` for their output. Recompile the manuscript after replacement. The printed table values and figure captions are not changed by these commands.

| Included PDF and R basename | Input CSV | Displayed values |
| --- | --- | --- |
| `power_comparison_alpha005` | `primary_comparison.csv` | 80 estimates, with one Monte Carlo SE |
| `power_comparison_alpha0025` | `primary_comparison.csv` | 80 estimates, with one Monte Carlo SE |
| `null_comparison_alpha005` | `primary_comparison.csv` | 60 estimates, with one Monte Carlo SE |
| `null_comparison_alpha0025` | `primary_comparison.csv` | 60 estimates, with one Monte Carlo SE |
| `pilot_power_vs_eta62` | `pilot_curves.csv` | 400 curve points and 16 selection markers |
| `cav_evidence62` | `cav_evidence.csv` | Six profiles, each with 51 release-time values |
| `gs_calibration61` | `gs_calibration.csv` | 100 powers and 100 mean capped durations, with their respective Monte Carlo SEs |

The primary plots preserve both selected e-processes and their original comparators. All four pilot panels share one y-axis scale. The clinical plot uses the q=0.25, floor=0.5 endpoint replay with no death delay; it retains all six right-continuous evidence paths, initial wealth one, a log evidence axis and the descriptive reference at 20. The LR-GT curve is the arithmetic average of the complete LR and GT evidence processes. The calibrated comparison uses the `GS_calibrated` procedure and includes nonrejections in capped duration means. Axis meanings are preserved. Figure dimensions retain the original aspect ratios to the nearest whole PDF point (within 0.2%).

`data/DATA_MANIFEST.json` identifies the original frozen CSV, selection rule, columns and SHA-256 hashes for each compact input. Values are copied as exact CSV field strings without recalculation or rounding. Where the larger repository's frozen sources are present, this check compares every copied field with its original:

```sh
python3 figures/verify_figure_sources.py --output-dir build/figures --output build/figures/FIGURE_PROVENANCE.json
```

The checker also verifies the actual R PDF producer, PDF dimensions within the R device's whole-point precision, source/data/output hashes and plotted-value counts. It needs only Python's standard library and Poppler's `pdfinfo`. It is optional for drawing figures.
