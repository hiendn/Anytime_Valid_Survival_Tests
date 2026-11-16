# Reproduce the November simulation evidence

Run the commands below from the repository root. The layout preserves sibling `revision/round61/` and `revision/round62/` directories for calibration and recovered-engine inputs. Current `main.tex`, `supplement.tex`, `tables/` and `figures/` are at the repository root.

The supplied numerical records remain the reference for manuscript values. Fresh R and Python reruns write separately. The new primary R implementation uses its own recorded random stream and does not reproduce NumPy's random numbers.

## Dependencies

Python needs NumPy, SciPy, pandas and Matplotlib. The original supplied run recorded Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 and Matplotlib 3.10.8. Current check runtimes are recorded separately; identical versions are not required for the deterministic tolerances checked here.

The primary R driver needs R, Rcpp, data.table, jsonlite, digest and a working C++ compiler. The recovered R/C++ path and archived-seed drivers use base R and Rcpp. The R saved-result verifier also uses jsonlite. The `interval` package is needed by parts of the historical benchmark pipeline, not by the advertised November native-R primary and saved-result commands.

## Check saved records

```sh
Rscript --vanilla revision/round62/simulations/verify_saved_results62.R --output build/verification/native_saved_results.json
python3 revision/round62/simulations/verify_outputs62.py --output build/verification/primary_aggregation.json
python3 revision/round62/simulations/verify_native_paths62.py --output build/verification/frozen_native_paths.json
python3 revision/round62/simulations/verify_actual_entry62.py --output build/verification/continuation.json
python3 revision/round62/simulations/verify_manuscript_tables62.py --output build/verification/manuscript_tables.json
```

The R verifier recomputes saved frequencies, Monte Carlo uncertainties, paired differences, all selection tie rules and companion summaries. The first Python verifier also checks saved pilot arrays, distinct phase keys and frozen calibration hashes. The second compares exported native-R subject/path fixtures on exactly the same records. The third reconstructs all 80,000 continuation replicate/level decisions, durations, study counts and actual entrants from saved paths. The fourth checks the 320 rows and 1,872 displayed quantities in the current empirical table includes. These checks generate no new latent data and do not change manuscript text or the frozen receipts.

## Run the primary comparison

The full native R implementation is:

```sh
Rscript --vanilla revision/round62/simulations/run_tuning_comparison62.R --output build/native_primary_full
```

Defaults use S1/S2, n=100, 200, 500, 1000 and 2000; exact and annual interval observation; alpha=0.05 and 0.025; 5,000 alternative pilot datasets; 10,000 held-out datasets per truth, increased to 50,000 null datasets at n=2000; and batch size 250. The CSV input `r_calibration/calibration.csv` contains the frozen independent information fractions and the order-statistic GS cutoffs. No Python installation is needed for this R run. R options and a bounded same-data audit are in [NATIVE_R62.md](NATIVE_R62.md).

To rerun the supplied Python experiment with its original default counts and NumPy seed construction:

```sh
python3 revision/round62/simulations/run_tuning_comparison62.py --output build/python_primary_full
```

Use `--validate-only` for its bounded path/threshold checks. Options include `--pilot`, `--evaluation`, `--large-null`, `--batch` and `--sample-sizes`. Changing these settings can change random streams and defines a different computational run. The frozen 1,000-path information and 20,000-path calibration inputs are reused by both implementations and are not regenerated.

Scientific figures can be recreated from the supplied summaries in a separate directory:

```sh
python3 revision/round62/simulations/make_outputs62.py --output build/primary_figures
```

Use `--input DIR` to plot a fresh Python primary run. This helper reads NumPy pilot arrays for its Brownian calculations; native R pilot arrays are saved as RDS and are not inputs to this plotting helper. These figures include moment-matched continuous-Brownian planning comparisons. Those values are approximations, not exact finite-sample powers. Building the manuscript uses the current table includes and figure files at the repository root.

## Run targeted native-R studies

```sh
Rscript --vanilla revision/round62/simulations/run_native_r_audit62.R --output build/native_fixed_tilt_audit
python3 revision/round62/simulations/verify_native_paths62.py --input build/native_fixed_tilt_audit --output build/verification/fresh_native_paths.json
Rscript --vanilla revision/round62/simulations/run_archive_seed_checks62.R --output build/archive_seed_check
Rscript --vanilla revision/round62/simulations/run_s3_paired62.R --output build/s3_paired_check
```

The first R driver exports subject/path fixtures and generates 50,000 fresh n=2000 null paths per S1/S2 scenario plus 10,000 fresh S1 n=500 alternative paths. Use `--paths-only` to export only bounded fixtures; `--null-reps` and `--alternative-reps` can change the fresh-study counts. The archived-seed driver regenerates four queried cells. The S3 driver reconstructs the frozen 1,000-path normalization pilot and evaluates a fresh 10,000-pair comparison separately from a 5,000-path archived-seed regeneration. All three R drivers locate their inputs relative to their own source and refuse to overwrite nonempty output directories.

The supplied native receipts record R 4.5.0/Rcpp 1.0.14, while the earlier historical environment used R 4.4.0 on arm64 macOS. Agreement is assessed from actual outputs. Original isolated runtime binaries, package downloads and compiler caches are excluded from this repository.

## Run the companion observation-mechanism experiment

```sh
python3 revision/round62/run_prospective62.py --output build/prospective_full
```

Defaults use 10,000 replicate sequences per cell, staggered entry, missed visits, optional continuation and the larger visit-binning stress grids. The supplied `prospective_results/` has the corrected actual entrant counts. `reaggregate_continuation62.py` documents the one-time correction of earlier nominal-entry summaries; it is not needed after a new run of the corrected driver.

`verify_actual_entry62.py` reads the frozen supplied companion outputs by default. The R saved-result verifier independently checks their aggregate summaries and the closed-form actual entrant identity. Neither check interprets newly simulated results as clinical validation.

## Scientific interpretation and provenance

Growth selection maximizes mean terminal log evidence; power selection maximizes the probability of crossing 1/alpha by the planned horizon on the same candidate grid. Both selectors use the true simulated alternative in an independent pilot. Neither is an unrestricted power optimum. Evaluation errors and intervals condition on the realized pilot, normalization, information fractions and GS cutoffs; they exclude variability from repeating those choices. Paired errors use within-dataset differences.

The exact process is inspected at every failure, while GS is inspected annually. The saved annual-only exact processes retain the selected full-path coefficient. GS calibration is specific to the generating model and alpha. Wilson intervals describe individual Monte Carlo frequencies and are not simultaneous guarantees across all cells.

`results/design_and_validation.json` records original Python settings, independent seed keys and source/result hashes. `native_r_results/provenance.json` records the supplied native run. `validation_20261116/` contains new compact execution receipts. Historical receipts are retained as historical records; current script hashes and file identities belong to the repository's current manifest. Most old raw paired batches were not recovered, so targeted regenerations are not presented as the missing original covariance or as a replay of every archived design.
