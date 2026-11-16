# Current native validation receipts

These checks were executed on 16 November 2026 against the code in this repository. They are separate from the historical receipts supplied with the manuscript archives.

- `native_saved_results.json`: full native R reaggregation of the saved primary and companion decisions, pilot selection and paired uncertainties.
- `fresh_native_paths.json`: Python comparison of new R/C++ subject/path fixtures on identical records.
- `native_primary_design.json`, `native_primary_runtime.txt`: bounded new R primary run and its independent random streams.
- `native_primary_same_data.json`: independent Python check of all pilot curves, selections, held-out coefficients, rejections and stopping outcomes on the exact new R subject records.
- `CURRENT_RUNS.json`: commands and source/output hashes. Raw implementation-check subjects and decisions are temporary build outputs and are not substituted for the frozen manuscript results.

The primary check uses 100 pilots and 400 evaluation datasets per truth in each S1/S2 n=100 design. These counts verify implementation and do not estimate powers precisely. No deterministic discrepancy requiring a manuscript-number change was found. The complete manuscript simulation grids were not rerun in this update.
