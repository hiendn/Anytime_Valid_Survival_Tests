# Native R implementation and current validation

`run_tuning_comparison62.R` implements the primary independent growth/power selection experiment in R, using the recovered R/C++ table engine. It handles S1/S2, the five sample sizes, exact and annual interval observations, both one-sided levels, the full 50-point tilt grid, annual-only versions of the selected exact processes, the calibrated GS and fixed score comparators, and diagnostic fixed tilts. It saves pilot arrays, complete paired evaluation outcomes, selected coefficients, Monte Carlo errors, paired contrasts, seeds, runtime and source hashes.

The supplied manuscript tables remain tied to the frozen Python evaluations in `results/`. R uses an independent, explicitly recorded L'Ecuyer-CMRG stream. Fresh R simulation estimates can differ by ordinary Monte Carlo error. The independent same-subject check described below compares calculations without assuming that R and NumPy produce the same random numbers.

## Run the primary experiment in R

The driver needs R, Rcpp, data.table, jsonlite, digest and a C++ compiler. It locates its supporting code relative to its own path and can be called from any working directory. Output paths are relative to the caller's working directory. It refuses to overwrite a nonempty output directory.

From the repository root, the full native R experiment is:

```sh
Rscript --vanilla revision/round62/simulations/run_tuning_comparison62.R --output build/native_primary_full
```

Defaults are 5,000 independent alternative pilot datasets, 10,000 held-out datasets per truth, and 50,000 held-out null datasets at n=2000; batch size 250. Sample sizes are 100, 200, 500, 1000 and 2000, and both S1/S2 are included. These settings can take substantially longer than a bounded implementation check.

A bounded run, with subject records exported for independent checking, is:

```sh
Rscript --vanilla revision/round62/simulations/run_tuning_comparison62.R --sample-sizes 100 --pilot 100 --evaluation 400 --large-null 400 --batch 100 --export-subjects --output build/native_primary_check
python3 revision/round62/simulations/verify_native_primary62.py --input build/native_primary_check --output build/verification/native_primary_same_data.json
```

`--sample-sizes` and `--scenarios` accept comma-separated values. `--calibration PATH` selects the CSV of frozen GS inputs. The optional `--export-subjects` flag can create large files in a full run and is intended for bounded same-data audits.

`r_calibration/calibration.csv` supplies plain CSV information fractions and GS constants for the R driver; no Python step is required to run R with this committed file. Its companion manifest records the hashes of all 20 frozen NumPy calibration inputs. To recreate the CSV from those inputs, run:

```sh
python3 revision/round62/simulations/export_r_calibration62.py
```

The export recalculates the recorded order-statistic cutoffs at alpha=0.05 and 0.025 and preserves each scalar at full floating-point precision. It does not regenerate calibration samples.

## Verify frozen results in R

```sh
Rscript --vanilla revision/round62/simulations/verify_saved_results62.R --output build/verification/native_saved_results.json
```

This independently reaggregates the saved primary decisions, all selected coefficients and tie rules, the paired uncertainties and the prospective/continuation/binning summaries. It checks the actual entrant identity for every continuation replicate. It generates no new simulated datasets.

The recovered R engine can also generate complete subject/path fixtures:

```sh
Rscript --vanilla revision/round62/simulations/run_native_r_audit62.R --paths-only --output build/native_r_fixtures
python3 revision/round62/simulations/verify_native_paths62.py --input build/native_r_fixtures --output build/verification/native_r_paths.json
```

Omitting `--paths-only` runs the supplied targeted fresh simulation study. Its null and alternative counts can be changed with `--null-reps` and `--alternative-reps`. The archived-seed and S3 paired drivers accept `--output PATH` and also require a fresh directory. The original supplied numerical results and provenance receipts are retained separately.

## Checks executed on 16 November 2026

The current native checks used R 4.4.0 on arm64 macOS. Compact receipts are retained in `validation_20261116/`; full temporary records remain outside the versioned scientific results.

- Native R reaggregation checked 1,120,000 primary scheme/alpha rows, 608 summaries, 928 within-scheme paired contrasts, 304 cross-scheme contrasts, all 80 selections, and 560,000 companion replicate rows. All 91,832 numeric comparisons passed; maximum absolute discrepancy was 1.066e-14.
- The bounded native R primary run used 100 pilot datasets and 400 null plus 400 alternative datasets for each of S1/S2 at n=100. This produced 6,400 scheme/alpha replicate rows. These small counts test implementation and do not estimate the manuscript powers precisely.
- Independent Python calculations on exactly those exported R subjects reproduced all 16 selected coefficients and every one of 51,200 method/replicate rejection and stopping outcomes. Maximum terminal log-evidence discrepancy was 3.882e-13 and maximum pilot-curve discrepancy was 1.191e-13; the exported frozen GS scalars agreed exactly.

These deterministic checks found no numerical discrepancy requiring a change to the frozen manuscript results. They do not establish clinical observation assumptions, distribution-free GS validity, repeated-tuning uncertainty, or a full rerun of every manuscript simulation.
