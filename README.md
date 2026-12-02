# Anytime-valid weighted survival tests for exact and interval-censored data

Code, public example data, numerical results and manuscript by **Hien Duy Nguyen**. Liming Xiang is thanked in the manuscript acknowledgements for useful discussions and feedback.

## Current manuscript

[main.pdf](main.pdf) is the canonical **88-page combined manuscript**, synchronised on 19 November 2026. Main pages 1–40 are followed by supplementary pages S1–S48. [main.tex](main.tex) includes [supplement.tex](supplement.tex); compile `main.tex` to produce the single document. The PDF and both LaTeX sources were compared byte-for-byte with the live canonical Overleaf project before synchronization.

Section 5 is **Clinical Illustrations**. It includes CAV in Section 5.2 and **Psoriatic arthritis in Section 5.3**. Section 4.5 is **Mixed observation schemes** and Section 4.6 is **Failures of visit grouping**. Clinical construction details remain in Supplementary Section S5.

Both clinical examples are descriptive illustrations under their stated event, censoring and retrospective release conventions. CAV time is measured in years since transplantation. PsA time is measured from the first damage-free record in the **stored units**; no conversion to years or negative observations at nominal bin edges are introduced. Computational reproduction does not establish the conditional observation assumptions needed for an anytime-valid clinical test.

The simulation comparison distinguishes independent pilot selection for terminal log-growth from selection for finite-horizon crossing power at one-sided levels 0.05 and 0.025. Saved results include paired outcomes, selection curves, frozen model-specific GS calibration, prospective recruitment and missed-visit experiments, optional continuation and visit-grouping stress tests.

## Verify the current package

Python dependencies are listed in [requirements.txt](requirements.txt). From the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 Verify_Results.py
```

The verifier checks file identities, the combined PDF page count, saved simulation aggregation and paired uncertainty, imported identical-data R/Python comparisons, continuation entries, all 14 included empirical tables, the additional embedded mixture/calibration arithmetic, the PsA replay, and the eight figure/input mappings. Fresh outputs go under `build/`; frozen reference results are preserved.

The table checks cover 359 non-overlapping rows with 2,077 displayed numeric values and five no-crossing entries. Separate arithmetic checks cover 200 embedded Cmix/Wmix values and three GS calibration examples. The continuation mean 2.194 is checked against the exact fraction 21,935/10,000. The PsA deterministic replay reproduces all 20 saved CSV files, comprising 2,125 rows, from the pinned public CSV.

[VERIFICATION.json](VERIFICATION.json) records the checks actually executed for this update. The saved-data checks include 1,120,000 primary scheme/level/replicate rows, 44,082 imported identical-data R/Python factor comparisons and 80,000 continuation decisions. These checks do not rerun the full latent simulation grid. Historical execution receipts remain historical and are distinguished from the current run.

## Reproduce the figures

The December 2026 combined manuscript uses three figures, all rendered in base R by `Rscript --vanilla Current_Figures.R`; see [figures/README.md](figures/README.md#figures-in-the-december-2026-combined-manuscript).

The manuscript includes eight canonical Matplotlib PDFs. Each has an editable base-R plotting source under [figures/](figures/). A Python route also renders all eight from five compact CSV inputs. These commands write regenerated figures separately:

```sh
python3 Reproduce_Figures.py
Rscript --vanilla Reproduce_Figures.R
```

The canonical PDFs are preserved so the manuscript layout stays unchanged. The regenerated plots retain the checked numerical series, but fonts and layout can differ. Recovered original Python plotting code supports seven figures; the GS calibration Python renderer is an explicitly documented reconstruction from the frozen calibration data. The figure verifier distinguishes canonical file identity from generated Python and R output. See [figures/README.md](figures/README.md) for individual commands, data provenance and the checks performed.

Python rendering and numerical checks were executed for this synchronization. R was unavailable in the current execution environment, so the new PsA R renderer has not been executed here. Existing R execution receipts document their original runs; they are not presented as new checks.

## Clinical and simulation reproduction

The current PsA replay and its comparison verifier are documented in [revision/round63/clinical/README.md](revision/round63/clinical/README.md). Its code reconstructs the nominal comparison tables, endpoint disclosures, factors and evidence paths at widths 3, 6 and 12 without changing the stored time units.

The CAV replay is implemented in Python and base R. The primary selection/evaluation R driver uses Rcpp and the recovered R/C++ event-table engine; its saved-result verifier uses `jsonlite`, and the primary driver also uses `data.table` and `digest`.

```r
install.packages(c("Rcpp", "data.table", "jsonlite", "digest"))
```

The independent saved-result checks and raw-data CAV reconstruction can be run with:

```sh
Rscript --vanilla Verify_Results.R
```

This R entry point reaggregates primary, prospective, continuation and visit-grouping decisions and reconstructs CAV. PsA reconstruction is checked by the separate Python route above. A bounded fresh primary R experiment is:

```sh
Rscript --vanilla revision/round62/simulations/run_tuning_comparison62.R --sample-sizes 100 --pilot 100 --evaluation 400 --large-null 400 --output build/primary-r-small
```

Omitting the sample-size and replication options runs the full primary R grid and takes substantially longer. R uses its own recorded random streams, so fresh Monte Carlo estimates need not equal the frozen Python estimates. No full grid was rerun for this synchronization.

See [the simulation guide](revision/round62/simulations/REPRODUCTION62.md), [the CAV guide](revision/round62/clinical/README.md) and [the PsA guide](revision/round63/clinical/README.md) for source data, seeds, conventions and complete commands. The prospective latent-data driver remains in Python.

## Build and update Overleaf

```sh
bash build.sh
python3 scripts/make_overleaf_package.py
```

A complete TeX Live installation with pdfLaTeX and latexmk is required. The package builder writes a compact source ZIP under `build/` containing the combined manuscript, all table and figure assets, and compact plotting sources/inputs. Select `main.tex` as the main document in Overleaf. Overleaf compiles the manuscript using the supplied PDF figures; it does not execute the plotting or simulation scripts.

The published `main.pdf` is the live Overleaf output, not a local TeX rebuild. The local TeX installation lacked its `pdflatex.fmt` format; the actual manuscript build is therefore verified through Overleaf. Dated records in [validation/](validation/) identify the live source/PDF check and distinguish it from the failed local environment check.

## Files and provenance

| Path | Contents |
| --- | --- |
| `main.tex`, `supplement.tex`, `main.pdf` | Canonical combined manuscript, sole author Hien Duy Nguyen |
| `tables/` | All 14 current included empirical tables |
| `figures/` | Eight canonical PDFs, R/Python plotting sources, five compact data inputs and provenance |
| `revision/round63/clinical/` | Current PsA replay, frozen outputs and portable verifier |
| `revision/round63/checks/` | Current clinical-table and embedded arithmetic checks |
| `revision/round62/simulations/` | Growth/power comparison, native R driver, saved decisions and checks |
| `revision/round62/prospective_results/` | Recruitment, missed-return, continuation and visit-grouping outputs |
| `revision/round62/clinical/` | Pinned public data and CAV calculations in Python and R |
| `revision/round61/` | Frozen calibration inputs and recovered R/C++ support |
| `validation/` | Dated execution and source-synchronization records |
| `MANIFEST.json` | SHA-256 and byte counts for the public payload |
| `historical/october-2026/` | Superseded source/results retained for provenance |

The original input archives are identified in [revision/ARCHIVE_INPUTS.json](revision/ARCHIVE_INPUTS.json); the 19 November synchronization record identifies the later canonical source and reproducibility archives. `MANIFEST.json` inventories the files actually included in this version. Historical manifests and receipts retain the original environments and hashes. The manuscript's older data-accessibility commit pin identifies its earlier R simulation base; the current root and Round 63 code provide the subsequent PsA additions and synchronized package.

The clinical examples are public `msm` 1.8.2 data. Original package metadata and licence attribution are retained in `revision/round62/clinical/data/`, [data/README.md](data/README.md) and [data/GPL-2](data/GPL-2). No new repository-wide licence for the author's code is asserted. Private reviewer comments and author decisions are not included in this public payload.

## Contact

Hien Duy Nguyen: h.nguyen5@latrobe.edu.au
