# Revised CAV descriptive replay

This directory reproduces the 16 November 2026 CAV calculations from the public `msm` 1.8.2 example data. The current PsA descriptive illustration is implemented separately in [Round 63](../../round63/clinical/README.md). That replay retains the stored time units and actual observed records, with no invented negative observations at nominal bin edges. Both illustrations are included in the canonical combined manuscript.

The CAV result is a retrospective, descriptive replay. First recorded CAV is the event; subjects without recorded CAV contribute a final-negative endpoint at their last nonfatal assessment. The primary replay declares that endpoint record disclosed in its rounded endpoint bin. This declaration is a retrospective convention, not documented prospective availability. A secondary replay delays disclosure of final-negative endpoints for subjects who die before CAV until their recorded death.

## Reproduce in R

Base R is sufficient. No contributed R packages or Python installation are required:

```sh
Rscript --vanilla revision/round62/clinical/run_clinical_R62.R --output-dir build/clinical_R
Rscript --vanilla revision/round62/clinical/clinical_verify_R62.R --output-dir build/clinical_R_checks
```

Run these commands from the repository root. Both scripts locate the pinned data and frozen CSVs relative to their own files, so invocation from another directory also works. Use an output folder distinct from the archived `results/`; the scripts reject that directory and leave the saved reference outputs untouched.

`run_clinical_R62.R` reconstructs the eligible cohort, completed comparison intervals, rounded tables, endpoint-disclosure histories, pre-release Kaplan–Meier weights, exact hypergeometric factors, evidence paths, summaries and tilt ranges. It evaluates all three bin widths (`0.1`, `0.25`, `0.5`), both inverse-profile floors (`0.5`, `0.25`) and both disclosure conventions. The five profiles are LR, GB, PP, FH and GT, with an additional equal LR–GT mixture. It compares the regenerated quantities with 32 frozen CSV files and enumerates the conditional support at every observed margin and working tilt.

All profiles lie in `[0,1]`. The fixed eta mixture is `-log(2)`, `-log(1.5)`, `log(1.5)`, `log(2)`. The GT profile is `a / max(S,a)`, with primary `a=0.5` and sensitivity `a=0.25`. Thus effective odds ratios remain in `[0.5,2]`. The weight at a release uses only endpoint records disclosed in earlier bins; all tables in the same release share that pre-release history. The KM summary describes first recorded detection, rather than latent onset.

The R output directory contains regenerated CSVs, `comparison_checks_R62.csv`, `verification_R62.json` and an R session record. `--no-compare` skips comparison with the frozen archive while retaining the raw-data and conditional-support checks. `clinical_verify_R62.R` supplies the earlier independent raw-export, cohort, original-table, original-path, replacement-KM and revised-factor checks; it also writes to a fresh directory.

The compact receipts in `validation_R_2026-11-16/` record the executed R 4.4.0 checks made during this GitHub integration. They confirm numerical agreement with the supplied November outputs. They do not establish clinical exchangeability, noninformative attendance or censoring, prospective availability of final-negative status, absence of confounding, or a power ranking among the weighting profiles.

## Frozen inputs and outputs

The pinned public R data object is `data/msmdata_1.8.2.rda`, with SHA-256 `ab0f594bd8f9c12482ed9a45e4dda9440a63474e738e7abaae224eba4a3eb21c`. Its source Git blob is `9693c619b5381077b028325dd76c6a3c08635e70`. The accompanying CSV exports and original package documentation are in `data/`.

- `results/cav_revised_summaries62.csv` contains all 72 weight/configuration summaries.
- `results/cav_revised_paths62.csv` contains all 4,248 monitored evidence-path rows.
- `results/cav_revised_tilt_ranges62.csv` records the profile and effective-tilt ranges.
- `results/cav_information62.csv` records the table, interval and informative-event counts.
- `results/cav_km_history_*.csv` and `results/cav_endpoint_releases_*.csv` record the disclosed histories used by the weights.
- `results/cav_revised_cells_*.csv` and `results/cav_revised_factors_*.csv` give the primary-floor tables and individual likelihood factors.
- `figures/cav_evidence62.pdf` is the supplied manuscript figure.

The Python reconstruction sources and their supplied provenance/check records are retained for comparison. Those original receipts describe the supplied archive; the newly executed R integration checks have separate receipts. The Python scripts write to their adjacent `results/` and `figures/` directories, so run them only in a separate copy if regenerating that source implementation. NumPy, pandas, SciPy and matplotlib are required for those Python calculations. The optional `export_msm62.py` uses the included local reader wheels to recreate the CSV exports; native R reads the pinned object directly.

These are public example data, not newly collected clinical data. `data/DESCRIPTION_1.8.2` states the data source package licence as GPL (>=2); the repository retains the [GPL licence text](../../../data/GPL-2). The optional reader wheels retain their bundled licence notices. The calculations use the endpoint, censoring and release conventions stated in the manuscript; numerical agreement does not validate the clinical observation assumptions.
