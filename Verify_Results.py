#!/usr/bin/env python3
"""Verify the current file manifest, saved outcomes and manuscript tables."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, default=ROOT / "build/verification/current.json")
parser.add_argument("--with-r", action="store_true", help="Also rebuild the CAV replay and reaggregate saved results in R")
args = parser.parse_args()
args.output = args.output.resolve()
if args.output.is_relative_to(ROOT) and not args.output.is_relative_to(ROOT / "build") and args.output != ROOT / "VERIFICATION.json":
    parser.error("Choose an output under build/, outside the repository, or the designated VERIFICATION.json receipt")
manifest = json.loads((ROOT / "MANIFEST.json").read_text())
for name, record in manifest["files"].items():
    path = ROOT / name
    if not path.is_file() or path.stat().st_size != record["bytes"]:
        raise AssertionError(f"Missing file or size mismatch: {name}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
        raise AssertionError(f"SHA-256 mismatch: {name}")
for name, pages in [("main.pdf", 85)]:
    assert len(PdfReader(ROOT / name).pages) == pages, name
args.output = args.output.resolve()
args.output.parent.mkdir(parents=True, exist_ok=True)
receipt_directory = ROOT / "build/verification/current-checks"
receipt_directory.mkdir(parents=True, exist_ok=True)
scripts = {
    "saved_aggregation": "verify_outputs62.py",
    "imported_native_paths": "verify_native_paths62.py",
    "actual_entry": "verify_actual_entry62.py",
    "manuscript_tables": "verify_manuscript_tables62.py",
}
checks = {}
for name, filename in scripts.items():
    receipt = receipt_directory / (name + ".json")
    command = [sys.executable, str(ROOT / "revision/round62/simulations" / filename), "--output", str(receipt)]
    result = subprocess.run(command, cwd=ROOT, check=True, text=True, capture_output=True)
    checks[name] = json.loads(receipt.read_text())
    print(name + ": passed", flush=True)
figure_receipt = receipt_directory / "current_r_figures.json"
subprocess.run([sys.executable, str(ROOT / "figures/verify_figure_sources.py"), "--output-dir", str(ROOT / "figures"), "--output", str(figure_receipt)], cwd=ROOT, check=True, capture_output=True, text=True)
checks["current_r_figures"] = json.loads(figure_receipt.read_text())
print("current_r_figures: passed", flush=True)
if args.with_r:
    subprocess.run(["Rscript", "--vanilla", str(ROOT / "Verify_Results.R"), "--output", str(receipt_directory / "native-r")], cwd=ROOT, check=True)
report = {
    "passed": True,
    "manuscript_version": "17 November 2026 R-figure update; combined 85-page manuscript (39 main + 46 supplementary)",
    "files_hashed": len(manifest["files"]),
    "manifest_sha256": hashlib.sha256((ROOT / "MANIFEST.json").read_bytes()).hexdigest(),
    "python": sys.version,
    "r_checks_executed": args.with_r,
    "current_figures_generated_in_R": True,
    "checks": checks,
    "scope": "File identity, saved-decision aggregation, imported identical-data R/Python paths, continuation entries and displayed empirical tables. Optional R checks regenerate CAV from pinned raw data and independently reaggregate saved decisions. No complete latent simulation grid rerun or clinical observation-model validation is claimed.",
}
args.output.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({k:v for k,v in report.items() if k != "checks"}, indent=2))
