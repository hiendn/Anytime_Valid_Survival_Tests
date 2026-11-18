# PsA descriptive replay

This directory reproduces the PsA illustration in the current main manuscript
and supplement from the pinned public `msm` 1.8.2 example data. It uses the
numerical values of the stored `months` field without a physical time conversion.
Nominal bin edges label comparisons; the calculation does not add examinations
or negative states at those edges.

The calculation is deterministic and descriptive. Its endpoint and release
rules are retrospective analysis conventions. Agreement with the archived
results does not establish a prospective visit process, the conditional count
law, absence of confounding, or inference about latent clinical onset.

## Run and verify

From the repository root, with its Python requirements available:

```sh
python revision/round63/clinical/verify_psa63.py
python revision/round63/clinical/verify_psa63.py --replay
```

The first command checks the frozen CSV checksums, recomputes summaries from the
saved paths, and checks the canonical manuscript table cells. The second command
also regenerates the deterministic calculation in `build/psa_replay63/` and
compares all 20 resulting CSVs. The JSON receipt identifies whether it checked
frozen outputs, compared an existing run, or executed a fresh replay.

The replay requires NumPy, pandas, SciPy and matplotlib, already listed in the
root `requirements.txt`. The verifier requires NumPy and pandas. No R runtime,
new data download or Monte Carlo run is required. Use normal Python execution;
the replay's scientific consistency checks use Python assertions.

Both scripts resolve their defaults from their file locations. The replay can
be called from another working directory; its default output is the repository's
`build/psa_replay63/`. To make every path explicit:

```sh
python revision/round63/clinical/psa_replay63.py \
  --data revision/round62/clinical/data/psor_msm_1.8.2.csv \
  --reference-tables revision/round62/clinical/results/psor_tables_native_units62.csv \
  --output build/psa_replay63
python revision/round63/clinical/verify_psa63.py \
  --results build/psa_replay63 \
  --reference-results revision/round63/clinical/results \
  --manuscript-root .
```

Choose an output folder outside the archived `results/`. The replay rejects that
directory and its descendants. Its CLI output-path default and guard are the
only changes from the supplied round-63 numerical source. The scientific
functions and constants are unchanged. The verifier reads files and prints a
JSON receipt; with `--replay` it first writes the deterministic replay to its
separate build directory. It does not modify the archived data or results.

## Inputs and conventions

The public R object, CSV export and package documentation are already preserved
in `revision/round62/clinical/data/`. The supplied data provenance identifies the
[CRAN msm 1.8.2 object](https://github.com/cran/msm/blob/1.8.2/data/msmdata.rda),
Git blob `9693c619b5381077b028325dd76c6a3c08635e70`. Its SHA-256 is
`ab0f594bd8f9c12482ed9a45e4dda9440a63474e738e7abaae224eba4a3eb21c`.
The CSV SHA-256 is
`7ff623c3020c360c5e1896432cdbe0d3119de6cc1d059132bb3bd9da87323931`.
Input and result checksums are recorded in `PROVENANCE63.json`.

The cohort contains 185 patients who are damage-free at baseline and have a
recorded baseline ESR category: 65 with low ESR and 120 without low ESR. There
are 18 and 54 first recorded progressions in these groups, respectively. The
calculation stratifies by baseline effusion status and aligns time to each
patient's baseline record.

For each width `q = 3, 6, 12`, histories stop at the first recorded state above 1.
The last actual assessment per nominal ceiling bin is retained. Comparisons
match the current bin, preceding retained bin and effusion stratum. Their margins
are checked exactly against the earlier round-62 nominal-table export. All 72
first progressions are retained at every width. No outcome or state is inserted
at a nominal boundary.

The first recorded progression defines the event endpoint; otherwise the last
recorded damage-free assessment defines the censoring endpoint. Endpoints are
declared disclosed at their bin ends. Before each release, the stratum
Kaplan–Meier profile uses only endpoints disclosed in earlier bins and
administratively censors undisclosed baseline members at the preceding boundary.
This temporary censoring in the working profile does not create examination
records or establish prospective knowledge of final-negative status.

The fixed profiles are `LR = 1`, `GB = N/Nbaseline`, `PP = S`, `FH = 1-S`, and
`GT = 0.5/max(S,0.5)`. Each profile averages three complete component processes
with coefficients `log(0.50)`, `log(0.67)` and `log(0.80)`. `LR--GT` averages the
complete LR and GT mixtures. Tables are processed by current bin, preceding bin
and stratum, and evidence is recorded after the full release.

## Frozen results and manuscript correspondence

The 20 CSV files in `results/` are unchanged from the supplied round-63 archive:

- `psa_baseline63.csv` and `psa_raw_intervals63.csv` define the selected cohort and
  its 231 actual preprogression intervals.
- `psa_members_q*.csv`, `psa_cells_q*.csv`, `psa_km_q*.csv`,
  `psa_endpoints_q*.csv` and `psa_factors_q*.csv` contain the three widths'
  retained observations, margins, profile histories, endpoint releases and
  individual log factors.
- `psa_paths63.csv`, `psa_summary63.csv` and `psa_counts63.csv` contain all 78 path
  rows, 18 weight/width summaries and three information summaries.

At width 6, 61 of the 72 progressions are in four informative comparisons out of
eight. Terminal evidence is 11.22 for LR, 3.55 for GB, 7.05 for PP, 1.64 for FH,
6.62 for GT and 8.92 for the equal LR–GT mixture. No path reaches the reference
value 20. The LR terminal values are 2.08 at width 3 and 7.32 at width 12.

The replay also writes table fragments and a PDF/PNG figure into its output
directory. It emits the summary fragment as `psa_evidence_summary63.tex`; the
manuscript uses the same numerical rows in `tables/psa_summary63.tex`. The
information table is `tables/psa_information63.tex`, and the manuscript figure is
`figures/psa_evidence63.pdf`. Generated caption wording and wrappers are not used
to overwrite the current manuscript.

The verifier checks all 20 CSVs, their frozen checksums, all displayed cells in
both PsA tables, and the replay's margin, independent KM and finite-support
diagnostics. It requires exact integers, Boolean values, labels and missingness;
floating values use absolute and relative tolerances of `1e-12`. Table cells are
compared exactly at published precision. PDF metadata, renderer-specific image
bytes and caption wording are excluded from byte comparison.

The portable receipt is `validation/verification_psa63.json`; all artifact names
in it are relative. Integration verification used Python 3.12.14, NumPy 2.3.5, pandas 2.2.3,
SciPy 1.17.0 and matplotlib 3.10.8. Both the supplied and staged replay reproduced
all 20 CSV files (2,125 data rows) byte for byte. A separate Python `rdata` 1.0.0
decode of the pinned R object reproduced the input CSV byte for byte. R was not
available and was not executed for these PsA checks. This receipt concerns this
deterministic replay, not independent clinical validation.

The example data retain the source package's GPL (>=2) notice in
`revision/round62/clinical/data/DESCRIPTION_1.8.2`; the repository includes the
[GPL text](../../../data/GPL-2). No private manuscript review or revision records
are included in this directory.
