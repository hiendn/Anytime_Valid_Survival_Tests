"""Read-only verification of integrated revision-62 empirical table values.

This checks displayed rounding against existing, previously validated CSV outputs.
It generates no simulated data and does not modify any manuscript source.
"""
from pathlib import Path
import hashlib
import json
import re
import pandas as pd

import argparse
_parser = argparse.ArgumentParser(description=__doc__)
_parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "verification_new" / "empirical_manuscript_table_check62.json")
_args = _parser.parse_args()
_args.output.parent.mkdir(parents=True, exist_ok=True)

ROOT = Path(__file__).resolve().parents[2]
PROJECT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "round62/simulations/results"
PROSPECTIVE = ROOT / "round62/prospective_results"
numbers_checked = 0
files_checked = {}
sources = {}


def read_csv(path):
    sources[str(path.relative_to(PROJECT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_csv(path)


summary = read_csv(RESULTS / "summary.csv")
paired = read_csv(RESULTS / "paired_differences.csv")
eta = read_csv(RESULTS / "selected_eta.csv")
prospective = read_csv(PROSPECTIVE / "prospective_summary.csv")
continuation = read_csv(PROSPECTIVE / "continuation_summary.csv")
binning = read_csv(PROSPECTIVE / "binning_summary.csv")


def one(frame, **keys):
    match = frame
    for key, val in keys.items():
        match = match.loc[match[key] == val]
    assert len(match) == 1, (keys, len(match))
    return match.iloc[0]


def check(cell, expected):
    global numbers_checked
    shown = re.findall(r"[-+]?\d+(?:\.\d+)?", cell)
    if not isinstance(expected, (tuple, list)):
        expected = [expected]
    assert len(shown) == len(expected), (cell, expected)
    for text, value in zip(shown, expected):
        decimals = len(text.split(".")[1]) if "." in text else 0
        tolerance = 0.5 * 10 ** (-decimals) + 1e-12
        assert abs(float(text) - float(value)) <= tolerance, (cell, text, value)
        numbers_checked += 1


def rows(name, expected_rows):
    path = PROJECT / "tables" / (name + ".tex")
    parsed = []
    for line in path.read_text().splitlines():
        if re.match(r"^\d", line):
            parsed.append([s.strip() for s in line.rstrip("\\ ").split("&")])
    assert len(parsed) == expected_rows, (name, len(parsed), expected_rows)
    files_checked[str(path.relative_to(PROJECT))] = {
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "rows": len(parsed),
    }
    return parsed


procedures = ["E_growth", "E_power", "GS", "Fixed"]
for name, truth, field, se in [
    ("tuning_power62", "Alternative", "probability", "mcse"),
    ("tuning_null62", "Null", "probability", "mcse"),
    ("tuning_stop62", "Alternative", "mean_capped_stop", "stop_mcse"),
]:
    for r in rows(name, 40):
        keys = dict(alpha=float(r[0]), n=int(r[1]), scenario=r[2], scheme=r[3].lower(), truth=truth)
        for proc, cell in zip(procedures, r[4:]):
            v = one(summary, procedure=proc, **keys)
            check(cell, [v[field], v[se]])

for r in rows("tuning_paired62", 40):
    v = one(paired, alpha=float(r[0]), n=int(r[1]), scenario=r[2], scheme=r[3].lower(),
            truth="Alternative", contrast="E_power minus E_growth")
    for cell, key in zip(r[4:], ["difference", "paired_mcse", "mean_stop_difference", "stop_difference_mcse"]):
        check(cell, v[key])

for r in rows("tuning_eta62", 80):
    v = one(eta, alpha=float(r[0]), n=int(r[1]), scenario=r[2], scheme=r[3].lower(), objective=r[4])
    check(r[5], v.eta)
    check(r[6], [v.theta_lower, v.theta_upper])
    check(r[7], [v.working_odds_lower, v.working_odds_upper])

for r in rows("prospective62", 24):
    v = one(prospective, alpha=float(r[0]), n=int(r[1]), alternative=r[2] == "Alt.", miss=float(r[3]))
    check(r[4], v.crossing)
    check(r[5], [v.lower, v.upper])
    check(r[6], v.mean_informative_events)
    check(r[7], v.mean_stop)

for r in rows("continuation62", 8):
    v = one(continuation, alpha=float(r[0]), n=int(r[1]), alternative=r[2] == "Alt.")
    check(r[3], v.initial_crossing)
    check(r[4], v.continuation_crossing)
    check(r[5], [v.gain, v.paired_mcse])
    check(r[6], [v.lower, v.upper])

for r in rows("continuation_cost62", 8):
    v = one(continuation, alpha=float(r[0]), n=int(r[1]), alternative=r[2] == "Alt.")
    check(r[3], v.mean_studies)
    check(r[4], v.mean_enrolled)
    check(r[5], v.mean_calendar_duration)

for r in rows("binning62", 24):
    v = one(binning, alpha=float(r[0]), n=int(r[1]), mechanism=r[2])
    check(r[3], v.crossing)
    check(r[4], v.mcse)
    check(r[5], [v.lower, v.upper])

# Main table prints alpha in subheadings rather than in every row.
path = PROJECT / "tables/main_power62.tex"
count = 0
for line in path.read_text().splitlines():
    if "One-sided" in line:
        alpha = float(re.search(r"alpha=(\d+\.\d+)", line).group(1))
    if re.match(r"^\d", line):
        r = [s.strip() for s in line.rstrip("\\ ").split("&")]
        for proc, cell in zip(procedures, r[3:]):
            v = one(summary, alpha=alpha, n=int(r[0]), scenario=r[1], scheme=r[2].lower(),
                    truth="Alternative", procedure=proc)
            check(cell, v.probability)
        count += 1
assert count == 16
files_checked[str(path.relative_to(PROJECT))] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "rows": count}

receipt = {
    "status": "passed",
    "scope": "All displayed outcome/profile quantities in ten new empirical table includes; numeric rounding only.",
    "checked_outcome_numbers": numbers_checked,
    "checked_table_rows": sum(x["rows"] for x in files_checked.values()),
    "files": files_checked,
    "data_sources": sources,
    "manuscript_sources": {
        name: hashlib.sha256((PROJECT / name).read_bytes()).hexdigest()
        for name in ["main.tex", "supplement.tex"]
    },
}
out = _args.output
out.write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps({k: receipt[k] for k in ["status", "checked_outcome_numbers", "checked_table_rows"]}))
