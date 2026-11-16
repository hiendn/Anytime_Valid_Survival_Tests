# Anytime-valid weighted survival tests for exact and interval-censored data

Code, public example data, numerical results and manuscript by Hien Duy Nguyen and Liming Xiang.

## Current manuscript

This repository contains the **16 November 2026 revision**: [main paper](main.pdf), 39 pages, and [supplement](supplement.pdf), 48 pages. The editable sources are [main.tex](main.tex), [supplement.tex](supplement.tex), [tables/](tables/) and [figures/](figures/). Keep both PDFs under these names so their external links work.

The current comparison distinguishes independent pilot selection for terminal log-growth from selection for finite-horizon crossing power, at one-sided levels 0.05 and 0.025. The numerical package includes paired outcomes, selection curves, frozen model-specific GS calibration, prospective recruitment and missed-visit experiments, optional continuation and visit-binning stress tests.

The PsA evidence demonstration is withdrawn. Its original record construction and physical time unit remain unresolved. The CAV illustration uses detection-time Kaplan–Meier summaries and bounded working alternatives. It is a retrospective descriptive replay; numerical agreement does not establish the observation, censoring or endpoint-disclosure assumptions. Those qualifications remain in the manuscript.

## Verify saved results

Python requires the packages in [requirements.txt](requirements.txt). From the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 Verify_Results.py
```

The verifier checks every file recorded in `MANIFEST.json`, both PDF page counts, 1,120,000 saved primary scheme/level/replicate rows, all selected pilot objectives, paired uncertainties, 44,082 imported identical-data R/Python factor comparisons, 80,000 continuation decisions and 320 empirical table rows containing 1,872 displayed values. New receipts go to `build/verification/`; frozen results are preserved.

These are saved-output and source-correspondence checks. They do not rerun the full latent simulation grid. `VERIFICATION.json` records the checks actually completed for this update and separates imported evidence from fresh local execution.

## Native R calculations

The corrected CAV replay is implemented in base R. The primary selection/evaluation driver uses Rcpp and the recovered R/C++ event-table engine. The R saved-result verifier uses `jsonlite`; the primary driver also uses `data.table` and `digest`.

```r
install.packages(c("Rcpp", "data.table", "jsonlite", "digest"))
```

Run the independent saved-result checks and raw-data CAV reconstruction with:

```sh
Rscript --vanilla Verify_Results.R
```

This reaggregates the primary, prospective, continuation and binning decisions, rebuilds the CAV comparisons and evidence paths from the pinned public R data, and runs the separate clinical audit of the numerical construction. It writes fresh outputs under `build/r-verification/`. The clinical reconstruction needs no contributed R packages. The numerical audit is separate from the outstanding human assessment of the clinical assumptions.

A bounded fresh primary R run is:

```sh
Rscript --vanilla revision/round62/simulations/run_tuning_comparison62.R --sample-sizes 100 --pilot 100 --evaluation 400 --large-null 400 --output build/primary-r-small
```

Omit the sample-size and replication options for the full primary R study: 5,000 alternative pilot datasets per design, 10,000 evaluations per truth/design, and 50,000 null evaluations at n=2000. Use a fresh output directory; the full grid takes substantially longer. R uses its own recorded random streams, so fresh Monte Carlo estimates need not equal the frozen Python estimates. The bounded R implementation was also compared with Python on identical exported subjects; see [validation/](validation/) and the simulation guide for executed coverage.

See [the simulation reproduction guide](revision/round62/simulations/REPRODUCTION62.md) and [clinical reproduction guide](revision/round62/clinical/README.md) for complete commands, seeds, fixed profiles and limitations. The prospective latent-data driver remains in Python.

## Reproduce figures and build the documents

```sh
Rscript --vanilla Reproduce_Figures.R
bash build.sh
```

The R command regenerates all seven current figures from saved results into `build/figures/`, using base R. It preserves the supplied publication figures; their numerical content is the same, while plotting style can differ. The LaTeX command builds the main paper and supplement with refreshed cross-document references. A standard TeX Live installation with pdfLaTeX and latexmk is required. The supplied PDFs and editable scientific text are unchanged from the uploaded November package because the executed R checks found no numerical correction to make.

## Files and provenance

| Path | Contents |
| --- | --- |
| `revision/round62/simulations/` | Current growth/power comparison, native R driver, saved decisions, paired results and checks |
| `revision/round62/prospective_results/` | Recruitment, missed-return, continuation and binning outputs |
| `revision/round62/clinical/` | Pinned public data and corrected descriptive CAV calculations in Python and R |
| `revision/round61/` | Frozen information/calibration inputs and recovered R/C++ support required by the current studies |
| `validation/` | Compact records of checks executed for this repository update |
| `MANIFEST.json` | SHA-256 and byte counts for the current public payload |
| `historical/october-2026/` | Superseded October source, results and commands, retained for provenance |

The supplied input archives are identified by SHA-256 in [revision/ARCHIVE_INPUTS.json](revision/ARCHIVE_INPUTS.json). The root manifest describes the files actually included here. Imported receipts under the scientific directories document their original runs; new receipts identify the current execution environment separately. Large raw pilot and evaluation files are included so the selection and paired calculations can be checked. The source ZIPs, temporary runs, private referee reports, draft responses and internal integration notes are not part of the public payload.

The clinical examples are public `msm` 1.8.2 data. Their original package metadata and data licence attribution are retained in `revision/round62/clinical/data/`, [data/README.md](data/README.md) and [data/GPL-2](data/GPL-2). Their inclusion does not represent new clinical data collection. No new repository-wide licence for the authors' code is asserted.

The earlier Round 8 manuscript also remains available at [manuscript-round8-2026-10-23](https://github.com/hiendn/Anytime_Valid_Survival_Tests/tree/manuscript-round8-2026-10-23). Use the commands at the repository root for the current revision. This update does not claim live Overleaf synchronization or journal submission.

## Contact

Hien Duy Nguyen: h.nguyen5@latrobe.edu.au
