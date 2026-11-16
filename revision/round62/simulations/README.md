# Revision-62 simulation code and evidence

This directory contains the 16 November primary comparison, native R implementation, saved replicate outcomes and independent checks. Current manuscript sources and table includes are at the repository root. Required calibration inputs and the recovered historical R/C++ engine are under `revision/round61/`.

The primary comparison separates growth selection from finite-horizon crossing-power selection on the same 50-point coefficient grid. Both selectors use independent true-alternative pilots and are scenario-informed planning benchmarks. Evaluation results condition on the realized tuning pilots and frozen GS calibration; their errors exclude repeated tuning and calibration variability.

## Saved scientific records

| Location | Contents |
| --- | --- |
| `results/summary.csv` | 608 procedure/design/level/truth summaries. |
| `results/selected_eta.csv` | 80 selected specifications, both pilot objectives and working-profile ranges. |
| `results/evaluation_*.csv.gz` | 1,120,000 scheme/level rows from 280,000 held-out latent datasets, with paired decisions and capped stopping times. |
| `results/pilot_*.npz`, `pilot_curves.csv` | Pilot terminal and maximum log evidence, annual score/information arrays, full objective curves and chosen coefficients. |
| `results/paired_differences.csv`, `paired_exact_interval.csv` | 928 within-scheme and 304 exact-versus-interval paired contrasts. |
| `native_r_results/` | Supplied fresh native-R fixed-tilt studies, deterministic subject/path fixtures and original provenance receipts. |
| `archive_seed_results/`, `s3_paired_results/` | Targeted archived-seed regenerations and separately labelled fresh paired experiments. |
| `manuscript_outputs/` | Supplied scientific figures, table calculations and heuristic Brownian planning comparisons. |
| `r_calibration/` | Plain CSV frozen GS inputs for running the new primary R implementation without Python. |
| `validation_20261116/` | Compact current validation receipts; these are separate from the supplied frozen result receipts. |

The prospective recruitment, missed-visit, optional-continuation and visit-binning experiments are in the parent directory's `run_prospective62.py`, `prospective_design62.json` and `prospective_results/`.

## Run and verify

From the repository root:

```sh
Rscript --vanilla revision/round62/simulations/verify_saved_results62.R --output build/verification/native_saved_results.json
python3 revision/round62/simulations/verify_outputs62.py --output build/verification/primary_aggregation.json
python3 revision/round62/simulations/verify_native_paths62.py --output build/verification/frozen_native_paths.json
python3 revision/round62/simulations/verify_actual_entry62.py --output build/verification/continuation.json
python3 revision/round62/simulations/verify_manuscript_tables62.py --output build/verification/manuscript_tables.json
```

These commands check supplied results and write new receipts, without resimulating or changing the manuscript. The repository's root verification commands also check the current source and artifact hashes.

The full primary experiment is available in R:

```sh
Rscript --vanilla revision/round62/simulations/run_tuning_comparison62.R --output build/native_primary_full
```

See [NATIVE_R62.md](NATIVE_R62.md) for bounded implementation checks, same-subject cross-language validation, dependencies and R options. See [REPRODUCTION62.md](REPRODUCTION62.md) for the frozen Python experiment, targeted R studies and companion prospective experiment. Full simulations take substantially longer than saved-result checks; choose fresh output directories.

## Scope of agreement

The supplied primary experiment used Python 3.12.14/NumPy 2.3.5. Its targeted native R studies used R 4.5.0/Rcpp 1.0.14 on x86-64 Linux. Current independent checks used the runtime recorded in their receipts, including R 4.4.0 on arm64 macOS. Neither cross-language agreement nor matching selected archived-seed cells recreates every original random stream or the entire historical environment.

Exact e-processes are inspected at all failures; the GS comparator is inspected annually. Annual-only versions of the selected exact processes use the coefficient selected for the full process. Grouped processes use their annual assessment grid. GS constants are calibrated separately by model and alpha and are not distribution-free finite-sample boundaries. Most original historical paired raw batches remain unavailable; the targeted regenerated pairs are explicitly identified.
