#!/usr/bin/env python3
"""Verify current mixture-table mappings and frozen GS calibration examples.

Reads the current supplement and unchanged saved outputs. No new simulation,
calibration, manuscript edit or source-data update is performed. Exact decimal
continuation means are covered by verify_current_tables63.py.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.stats import beta, betabinom, norm


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wilson(successes, size):
    z = norm.ppf(0.975)
    probability = successes / size
    divisor = 1 + z * z / size
    center = (probability + z * z / (2 * size)) / divisor
    half = z * math.sqrt(probability * (1 - probability) / size + z * z / (4 * size * size)) / divisor
    return [center - half, center + half]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    project = args.project.resolve()
    output = (args.output or project / "build/verification/canonical_arithmetic63.json").resolve()
    if output.is_relative_to(project) and not output.is_relative_to(project / "build"):
        parser.error("Choose an output under build/ or outside the repository")
    revision = project / "revision"
    source = project / "supplement.tex"
    text = source.read_text()
    sources = {"supplement.tex": sha(source)}

    def record(path):
        digest = sha(path)
        sources[str(path.relative_to(project))] = digest
        return digest

    def one(frame, **keys):
        selected = frame
        for key, value in keys.items():
            selected = selected.loc[selected[key] == value]
        assert len(selected) == 1, (keys, len(selected))
        return selected.iloc[0]

    def check_display(shown, expected, decimals, detail):
        tolerance = 0.5 * 10 ** (-decimals) + 1e-12
        assert abs(float(shown) - expected) <= tolerance, (detail, shown, expected, tolerance)

    mixture_source = revision / "round61/recovered_code/results/session/todo_production_2026-10-15/summary.csv"
    mixtures = pd.read_csv(mixture_source)
    record(mixture_source)
    mixture_checks = []
    expected_keys = {(n, scenario, scheme) for n in [100, 200, 500, 1000, 2000]
                     for scenario in ["S1", "S2", "S3", "S4", "S5"] for scheme in ["exact", "interval"]}
    for label, field, decimals in [("power", "rejection_probability", 3), ("stop", "mean_stop_capped", 2)]:
        marker = r"\label{tab:app-fixed-design-" + label + "}"
        assert text.count(marker) == 1, marker
        part = text.split(marker)[1].split(r"\end{longtable}")[0]
        header = next(line for line in part.splitlines() if line.startswith("$n$ &"))
        assert [cell.strip() for cell in header.split("&")][8:10] == ["Cmix", "Wmix"], header
        seen = set()
        for line in part.splitlines():
            if not re.match(r"^\d+\s*&\s*S[1-5]", line):
                continue
            row = [cell.strip() for cell in line.rstrip("\\ ").split("&")]
            n, scenario, scheme = int(row[0]), row[1], row[2].lower()
            key = (n, scenario, scheme)
            assert key not in seen, (label, "duplicate row", key)
            seen.add(key)
            for column, method in [(8, "LR_coefficient_mixture"), (9, "LR_FH_GT_mixture")]:
                saved = one(mixtures, n=n, scenario=scenario, scheme=scheme, truth="alternative", method=method)
                value = float(saved[field])
                check_display(row[column], value, decimals, (label, key, method))
                mixture_checks.append(dict(table=label, n=n, scenario=scenario, scheme=scheme,
                    method=method, raw=value, printed=float(row[column]), decimals=decimals))
        assert seen == expected_keys, (label, "full mixture row coverage", seen ^ expected_keys)
    assert len(mixture_checks) == 200

    calibration_directory = revision / "round61/work/gs_calibration61/final_verified_results"
    evaluation_directory = revision / "round62/simulations/results"
    calibration_csv = evaluation_directory / "calibration.csv"
    calibration = pd.read_csv(calibration_csv)
    record(calibration_csv)
    metadata_paths = [calibration_directory / "design_and_validation.json", evaluation_directory / "design_and_validation.json"]
    calibration_metadata, evaluation_metadata = [json.loads(path.read_text()) for path in metadata_paths]
    for path in metadata_paths:
        record(path)
    engine = revision / "round62/simulations/guarded_engine61.py"
    engine_hash = record(engine)
    assert calibration_metadata["scenarios"] == evaluation_metadata["scenarios"]
    assert calibration_metadata["script_sha256"] == evaluation_metadata["engine_sha256"] == engine_hash
    cases = []
    for scenario, n, scheme in [("S2", 2000, "exact"), ("S2", 2000, "interval"), ("S1", 200, "exact")]:
        calibration_path = calibration_directory / f"calibration_{scenario}_n{n}_{scheme}.npz"
        saved_calibration = np.load(calibration_path)
        scores, fractions = saved_calibration["max_score"], saved_calibration["information_fraction"]
        B = len(scores)
        order = math.ceil((B + 1) * 0.975)
        critical = float(np.sort(scores)[order - 1])
        saved = one(calibration, scenario=scenario, n=n, scheme=scheme, alpha=0.025)
        assert B == 20000 and order == 19501
        assert critical == float(saved.critical)
        calibration_hash = record(calibration_path)
        assert calibration_hash == saved.calibration_sha256 == evaluation_metadata["calibration_files"][calibration_path.name]
        assert np.array_equal(fractions, np.array(calibration_metadata["information"][f"{scenario}_n{n}_{scheme}"]["information_fractions"]))
        seed_filters = [(calibration_metadata, "information", "seed_sequence_entropy"),
                        (calibration_metadata, "calibration", "seed_sequence_entropy"),
                        (evaluation_metadata, "Null", "entropy")]
        seeds = [next(row[field] for row in metadata["seed_ledger"]
                      if row["scenario"] == scenario and row["n"] == n and row["phase"] == phase)
                 for metadata, phase, field in seed_filters]
        assert len(set(map(tuple, seeds))) == 3
        evaluation_path = evaluation_directory / f"evaluation_{scenario}_n{n}_null.csv.gz"
        evaluation = pd.read_csv(evaluation_path)
        evaluation = evaluation.loc[(evaluation.scheme == scheme) & (evaluation.alpha == 0.025)]
        size = len(evaluation)
        assert size == (50000 if n == 2000 else 10000)
        assert np.array_equal(np.sort(evaluation.replicate), np.arange(1, size + 1))
        successes = int(evaluation.GS_reject.sum())
        probability = successes / size
        aa, bb = B + 1 - order, order
        cases.append(dict(scenario=scenario, n=n, scheme=scheme, alpha=0.025,
            B=B, order_statistic=order, critical=critical,
            calibration_greater=int(np.sum(scores > critical)), calibration_equal=int(np.sum(scores == critical)),
            information_fractions=fractions.tolist(), calibration_sha256=calibration_hash,
            model_parameters=next(item for item in calibration_metadata["scenarios"] if item["name"] == scenario),
            identical_calibration_evaluation_model_parameters=True, identical_engine_sha256=engine_hash,
            information_seed=seeds[0], calibration_seed=seeds[1], evaluation_seed=seeds[2],
            evaluation_reps=size, evaluation_crossings=successes, evaluation_probability=probability,
            conditional_mcse=math.sqrt(probability * (1 - probability) / size),
            conditional_wilson95=wilson(successes, size), calibration_averaged_exchangeability_bound=aa / (B + 1),
            continuous_score_calibration_sd=float(beta.std(aa, bb)),
            continuous_score_calibration_central95=beta.ppf([0.025, 0.975], aa, bb).tolist(),
            continuous_score_predictive_upper_tail=float(betabinom.sf(successes - 1, size, aa, bb)),
            evaluation_file=str(evaluation_path.relative_to(project)), evaluation_sha256=record(evaluation_path)))

    section = text.split(r"\label{sec:gs-calibration-uncertainty}")[1].split(r"\subsection")[0]
    s2 = re.search(r"null frequencies are ([0-9.]+) and ([0-9.]+),.*?intervals \$\[([0-9.]+),([0-9.]+)\]\$ and \$\[([0-9.]+),([0-9.]+)\]\$", section, re.S)
    s1 = re.search(r"S1 \$n=200\$ exact frequency is ([0-9.]+), with interval \$\[([0-9.]+),([0-9.]+)\]\$", section)
    assert s2 and s1, "Current frozen-GS numerical examples were not found in the supplement"
    displayed = [[s2.group(1), s2.group(3), s2.group(4)], [s2.group(2), s2.group(5), s2.group(6)], list(s1.groups())]
    for case, shown in zip(cases, displayed):
        for value, expected in zip(shown, [case["evaluation_probability"], *case["conditional_wilson95"]]):
            check_display(value, expected, 5, (case["scenario"], case["n"], case["scheme"], "GS prose"))
        case["displayed_probability_and_interval"] = shown
    assert "500/20{,}001" in section and "$k=19{,}501$" in section

    result = dict(status="passed", scope="Saved-output checks of the 200 Cmix/Wmix entries in two embedded "
        "supplement tables and three frozen-GS examples, including nine displayed probability/interval numbers. "
        "These are additional to the 14 table includes checked by the table verifiers.",
        checked_mixture_table_rows=100, checked_mixture_values=len(mixture_checks), checked_GS_cases=len(cases),
        checked_GS_prose_values=9, data_sources=sources, mixture_checks=mixture_checks, GS_calibration=cases,
        displayed_rounding_tolerance="Half of the last displayed unit plus 1e-12; mixture power uses 3 decimals, "
                                    "mixture duration uses 2, and GS prose uses 5.",
        mixture_definition=dict(cmix_eta=["log(0.5)", "log(0.7)", "log(0.9)"], cmix_profile="LR",
            cmix_masses=[1/3]*3, wmix_profiles=["LR", "FH(0,1)", "GT"],
            wmix_eta=["log(0.5)", "log(0.7)", "log(0.9)"], wmix_mass_per_pair=1/9,
            mixture_unit="Complete accumulated processes"),
        limitations="Saved-output recomputation and table/prose mapping only. No fresh simulation or calibration. "
                    "Beta calibration diagnostics require continuous scores; with ties, strict rejection gives the "
                    "exchangeability bound rather than the continuous-score equality. MC intervals condition on frozen calibration.")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ["status", "checked_mixture_table_rows", "checked_mixture_values",
                                                 "checked_GS_cases", "checked_GS_prose_values"]}))


if __name__ == "__main__":
    main()
