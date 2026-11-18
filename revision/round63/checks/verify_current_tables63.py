#!/usr/bin/env python3
"""Check current clinical tables and continuation arithmetic from saved outputs.

This complements round62/simulations/verify_manuscript_tables62.py, which
continues to check the ten simulation table includes. No simulation is run,
and neither source data nor manuscript files are changed. Clinical checks
establish numerical correspondence for the declared descriptive replays;
they do not validate the observation model or the physical PsA time scale.
"""
import argparse
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    project = args.project.resolve()
    output = (args.output or project / "build/verification/current_tables63.json").resolve()
    if output.is_relative_to(project) and not output.is_relative_to(project / "build"):
        parser.error("Choose an output under build/ or outside the repository")
    source_hashes, tables, values, aggregate_checks = {}, {}, [], []
    # Absolute error for saved arithmetic (not a Monte Carlo acceptance band).
    arithmetic_atol = 1e-10

    def require(ok, detail):
        if not ok:
            raise AssertionError(detail)

    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    def read_csv(name):
        path = project / name
        source_hashes[name] = digest(path)
        return pd.read_csv(path)

    def one(frame, **keys):
        match = frame
        for key, value in keys.items():
            match = match.loc[match[key] == value]
        require(len(match) == 1, ("nonunique row", keys, len(match)))
        return match.iloc[0]

    def rows(name, count, columns):
        path = project / "tables" / (name + ".tex")
        result = [
            [cell.strip() for cell in line.rstrip("\\ ").split("&")]
            for line in path.read_text().splitlines() if re.match(r"^\d", line)
        ]
        require(len(result) == count, (name, "rows", len(result), count))
        require(all(len(row) == columns for row in result), (name, "columns"))
        tables[str(path.relative_to(project))] = {"sha256": digest(path), "rows": count}
        return result

    def check_cell(table, row, field, shown, expected, integer=False):
        if np.isscalar(expected) and pd.isna(expected):
            require(shown == "--", (table, row, field, shown, expected))
            values.append(dict(table=table, row=row, field=field, shown=shown, expected=None,
                               tolerance=0, kind="missing crossing"))
            return
        numbers = re.findall(r"[-+]?\d+(?:\.\d+)?", shown)
        expected = expected if isinstance(expected, (list, tuple)) else [expected]
        require(len(numbers) == len(expected), (table, row, field, shown, expected))
        for index, (text, value) in enumerate(zip(numbers, expected)):
            decimals = len(text.split(".")[1]) if "." in text else 0
            tolerance = 0 if integer else 0.5 * 10 ** (-decimals) + 1e-12
            require(abs(float(text) - float(value)) <= tolerance,
                    (table, row, field, shown, float(value), tolerance))
            values.append(dict(table=table, row=row, field=field, component=index,
                               shown=text, expected=float(value), tolerance=tolerance,
                               kind="integer" if integer else "display rounding"))

    def close(actual, expected, detail):
        require(np.allclose(actual, expected, rtol=0, atol=arithmetic_atol, equal_nan=True), detail)

    clinical = "revision/round62/clinical/results/"
    cav_summary = read_csv(clinical + "cav_revised_summaries62.csv")
    cav_ranges = read_csv(clinical + "cav_revised_tilt_ranges62.csv")
    cav_paths = read_csv(clinical + "cav_revised_paths62.csv")
    primary = dict(floor=0.5, delay_death=False)
    table = "clinical_evidence62"
    for row in rows(table, 18, 5):
        keys = dict(q=float(row[0]), weight=row[1], **primary)
        saved = one(cav_summary, **keys)
        for cell, field in zip(row[2:], ["max_e", "terminal_e", "first_crossing_20"]):
            check_cell(table, keys, field, cell, saved[field])
        path = cav_paths
        for key, value in keys.items():
            path = path.loc[path[key] == value]
        path = path.sort_values("look_time")
        require(len(path) > 0 and not path.look_time.duplicated().any(), (table, keys, "path"))
        crossed = path.loc[path.e >= 20]
        close([max(1.0, path.e.max()), path.e.iloc[-1], path.look_time.iloc[-1],
               crossed.look_time.iloc[0] if len(crossed) else np.nan],
              [saved.max_e, saved.terminal_e, saved.terminal_time, saved.first_crossing_20],
              ("CAV path aggregation", keys))
    aggregate_checks.append(dict(check="primary CAV path summaries", rows=18))

    table = "clinical_ranges62"
    for row in rows(table, 15, 6):
        keys = dict(q=float(row[0]), weight=row[1], **primary)
        all_rows = one(cav_ranges, scope="all", **keys)
        informative = one(cav_ranges, scope="informative", **keys)
        expected = [
            [all_rows.min_eta_weight, all_rows.max_eta_weight],
            [informative.min_eta_weight, informative.max_eta_weight],
            [all_rows.min_odds_ratio, all_rows.max_odds_ratio],
            [informative.min_odds_ratio, informative.max_odds_ratio],
        ]
        for cell, field, value in zip(row[2:], ["all coefficient", "informative coefficient",
                                              "all odds", "informative odds"], expected):
            check_cell(table, keys, field, cell, value)

    psa = "revision/round63/clinical/results/"
    psa_summary = read_csv(psa + "psa_summary63.csv")
    psa_counts = read_csv(psa + "psa_counts63.csv")
    psa_paths = read_csv(psa + "psa_paths63.csv")
    codes = ["LR", "GB", "PP", "FH", "GT", "LR--GT"]
    table = "psa_summary63"
    for row in rows(table, 3, 7):
        q = float(row[0])
        for code, cell in zip(codes, row[1:]):
            saved = one(psa_summary, q=q, weight=code)
            check_cell(table, dict(q=q, weight=code), "terminal_e", cell, saved.terminal_e)
            close(saved.terminal_e, saved.max_e, (table, q, code, "terminal equals maximum"))
            require(saved.max_e < 20 and pd.isna(saved.first_crossing_20),
                    (table, q, code, "no crossing of 20"))

    table = "psa_information63"
    for row in rows(table, 3, 5):
        q = float(row[0])
        saved = one(psa_counts, q=q)
        for cell, field, expected in zip(row[1:], ["records", "releases", "comparisons", "events"],
                [saved.retained_records, saved.releases,
                 [saved.informative_tables, saved.nominal_tables], [saved.informative_events, saved.events]]):
            check_cell(table, dict(q=q), field, cell, expected, integer=True)

    max_psa_path_error = 0.0
    total_cells = total_members = total_factors = 0
    for q in [3, 6, 12]:
        cells = read_csv(psa + f"psa_cells_q{q}.csv")
        members = read_csv(psa + f"psa_members_q{q}.csv")
        factors = read_csv(psa + f"psa_factors_q{q}.csv")
        total_cells += len(cells)
        total_members += len(members)
        total_factors += len(factors)
        require(not cells.update_id.duplicated().any(), (q, "unique comparison ids"))
        grouped = members.assign(group_event=members.group * members.event).groupby("update_id").agg(
            n=("id", "size"), n1=("group", "sum"), d=("event", "sum"), x=("group_event", "sum"))
        require(np.array_equal(grouped.index, cells.update_id), (q, "membership/comparison ids"))
        require(np.array_equal(grouped.to_numpy(), cells[["n", "n1", "d", "x"]].to_numpy()),
                (q, "membership/comparison counts"))
        variance = np.where(cells.n > 1,
            cells.d * cells.n0 * cells.n1 * (cells.n - cells.d) /
            (cells.n ** 2 * np.maximum(cells.n - 1, 1)), 0.0)
        close(variance, cells.variance, (q, "conditional hypergeometric variance"))
        require(np.array_equal(variance > 0, cells.informative), (q, "informative comparisons"))
        counts = one(psa_counts, q=q)
        actual_counts = [members.id.nunique(), len(members), cells.look_time.nunique(), len(cells),
                         int(cells.informative.sum()), int(cells.d.sum()),
                         int(cells.loc[cells.informative, "d"].sum())]
        require(actual_counts == [int(counts.patients), int(counts.retained_records), int(counts.releases),
                                   int(counts.nominal_tables), int(counts.informative_tables),
                                   int(counts.events), int(counts.informative_events)], (q, "PsA counts"))
        require(int(cells.d.sum()) == int(members.event.sum()) == 72, (q, "72 retained progressions"))
        require(len(factors) == len(cells) * 5 * 3, (q, "factor count"))
        require(not factors.duplicated(["update_id", "weight", "component"]).any(), (q, "unique factors"))
        require(set(factors.component) == {0, 1, 2}, (q, "three coefficient components"))
        for code in codes[:-1]:
            fs = factors.loc[factors.weight == code].sort_values(["update_id", "component"])
            for component, eta in enumerate(np.log([0.50, 0.67, 0.80])):
                component_factors = fs.loc[fs.component == component]
                require(np.array_equal(component_factors.update_id, cells.update_id), (q, code, component, "ids"))
                close(component_factors.eta, eta, (q, code, component, "coefficient"))
                close(component_factors.weight_value, cells["w_" + code], (q, code, component, "profile"))
                require(np.array_equal(component_factors.look_time, cells.look_time), (q, code, "release times"))
            logs = fs.pivot(index="update_id", columns="component", values="log_factor").cumsum()
            expected = pd.DataFrame({"look_time": cells.look_time.to_numpy(),
                                     "e": np.exp(logs).mean(axis=1).to_numpy()}).groupby("look_time").tail(1)
            path = psa_paths.loc[(psa_paths.q == q) & (psa_paths.weight == code)].sort_values("look_time")
            require(np.array_equal(path.look_time, expected.look_time), (q, code, "path release times"))
            close(path.e, expected.e, (q, code, "complete-process mixture"))
            close(path.log_e, np.log(expected.e), (q, code, "saved log path"))
            max_psa_path_error = max(max_psa_path_error, float(np.max(np.abs(path.e.to_numpy() - expected.e.to_numpy()))))
        width_paths = psa_paths.loc[psa_paths.q == q].pivot(index="look_time", columns="weight", values="e")
        close(width_paths["LR--GT"], (width_paths.LR + width_paths.GT) / 2, (q, "LR--GT complete-process average"))
        for code in codes:
            path = psa_paths.loc[(psa_paths.q == q) & (psa_paths.weight == code)].sort_values("look_time")
            saved = one(psa_summary, q=q, weight=code)
            close([max(1.0, path.e.max()), path.e.iloc[-1], path.look_time.iloc[-1]],
                  [saved.max_e, saved.terminal_e, saved.terminal_time], (q, code, "summary from paths"))
            require(path.e.max() < 20 and pd.isna(saved.first_crossing_20), (q, code, "path never reaches 20"))
    aggregate_checks.append(dict(check="PsA membership, counts, complete-process mixtures and path summaries",
        membership_rows=total_members, comparison_rows=total_cells, factor_rows=total_factors,
        path_rows=len(psa_paths), summary_rows=len(psa_summary), maximum_path_error=max_psa_path_error))

    prospective = "revision/round62/prospective_results/"
    continuation = read_csv(prospective + "continuation_replicates.csv.gz")
    saved_continuation = read_csv(prospective + "continuation_summary.csv")
    studies = []
    table = "continuation_cost62"
    for row in rows(table, 8, 6):
        keys = dict(alpha=float(row[0]), n=int(row[1]), alternative=row[2] == "Alt.")
        group = continuation
        for key, value in keys.items():
            group = group.loc[group[key] == value]
        require(len(group) == 10000 and not group.replicate.duplicated().any(), (keys, "replicates"))
        require(np.array_equal(np.sort(group.replicate), np.arange(10000)), (keys, "replicate ids"))
        require(group.studies.isin([1, 2, 3]).all(), (keys, "initiated studies"))
        total = int(group.studies.sum())
        exact_mean = Decimal(total) / Decimal(len(group))
        decimal_rounding = str(exact_mean.quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
        require(row[3] == decimal_rounding, (keys, "decimal mean studies", row[3], decimal_rounding))
        saved = one(saved_continuation, **keys)
        close([float(exact_mean), group.enrolled.mean(), group.duration.mean()],
              [saved.mean_studies, saved.mean_enrolled, saved.mean_calendar_duration], (keys, "resource means"))
        for cell, field, value in zip(row[3:], ["mean_studies", "mean_enrolled", "mean_calendar_duration"],
                                     [float(exact_mean), group.enrolled.mean(), group.duration.mean()]):
            check_cell(table, keys, field, cell, value)
        studies.append(dict(**keys, replicates=len(group), studies_sum=total, exact_mean=str(exact_mean),
                            printed_mean=decimal_rounding,
                            studies_counts={int(k): int(v) for k, v in group.studies.value_counts().sort_index().items()}))
    aggregate_checks.append(dict(check="continuation resource means and exact decimal mean studies", rows=len(continuation)))

    receipt = dict(status="passed", scope="Four clinical table includes and canonical continuation resource arithmetic; "
        "complements the ten simulation includes checked by verify_manuscript_tables62.py. Saved-output checks only.",
        checked_table_rows=sum(record["rows"] for record in tables.values()),
        checked_numeric_values=sum(value["kind"] != "missing crossing" for value in values),
        checked_missing_crossings=sum(value["kind"] == "missing crossing" for value in values),
        arithmetic_absolute_tolerance=arithmetic_atol,
        rounding_rule="Half of the last displayed unit plus 1e-12; integer counts exact. Mean initiated studies "
                      "uses exact integer numerator/denominator with Decimal ROUND_HALF_UP at three decimals.",
        tables=tables, data_sources=source_hashes, aggregate_checks=aggregate_checks,
        continuation_studies=studies, checked_values=values,
        manuscript_sources={name: digest(project / name) for name in ["main.tex", "supplement.tex"]},
        limitations="No new latent-data simulation, repeated-pilot uncertainty, clinical observation-model validation, "
                    "or physical-unit conversion for PsA. The CAV range table is checked against saved range output; "
                    "the CAV coefficient ranges are not regenerated from raw patient records here.")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({key: receipt[key] for key in ["status", "checked_table_rows", "checked_numeric_values", "checked_missing_crossings"]}))


if __name__ == "__main__":
    main()
