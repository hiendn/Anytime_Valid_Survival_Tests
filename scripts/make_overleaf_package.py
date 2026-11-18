#!/usr/bin/env python3
"""Create the canonical combined manuscript package and compact figure sources."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import zipfile
ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--output", type=Path, default=ROOT / "build/overleaf-package")
a = p.parse_args()
out = a.output.resolve()
if out == ROOT or out.is_relative_to(ROOT / "figures") or out.is_relative_to(ROOT / "revision"):
    p.error("Use a separate package directory, preferably under build/")
if out.exists() and any(out.iterdir()):
    p.error("Use a fresh package directory")
out.mkdir(parents=True, exist_ok=True)
files = [ROOT / n for n in ["main.tex", "supplement.tex", "main.pdf", "build.sh", "Reproduce_Figures.R", "Clinical_Figures.R", "Reproduce_Figures.py", "requirements.txt"]]
files += sorted(x for x in (ROOT / "tables").rglob("*") if x.is_file())
files += sorted(x for x in (ROOT / "figures").rglob("*") if x.is_file() and "__pycache__" not in x.parts and x.suffix != ".pyc")
records = {}
for src in files:
    rel = src.relative_to(ROOT)
    dest = out / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    records[str(rel)] = {"bytes": src.stat().st_size, "sha256": hashlib.sha256(src.read_bytes()).hexdigest()}
(out / "README.md").write_text("# Canonical combined manuscript\n\nSelect main.tex as the Overleaf main document and compile with pdfLaTeX. It includes supplement.tex and produces one 88-page PDF: main pages 1–40 followed by supplementary pages S1–S48. Hien Duy Nguyen is the sole author; Liming Xiang is thanked in the acknowledgements. Section 5 is Clinical Illustrations, including Psoriatic arthritis in Section 5.3.\n\nThe supplied eight figure PDFs are the canonical Matplotlib assets. Editable Python and base-R plotting routes and five compact CSV inputs accompany them. Regenerated figures are written separately; their typography can differ from the supplied PDFs. See figures/README.md for commands and the distinction between recovered plotting sources and the reconstructed GS renderer. Overleaf compiles the manuscript using the supplied PDF figures; it does not execute R or Python.\n\nRun python3 Reproduce_Figures.py or Rscript --vanilla Reproduce_Figures.R locally to regenerate all eight figures. Run bash build.sh to compile the combined manuscript with a complete TeX Live installation. The full public calculation and verification package is at https://github.com/hiendn/Anytime_Valid_Survival_Tests. The compact package supports manuscript compilation and figure rendering from saved values; deterministic clinical replays and saved simulation checks are in the repository.\n\nThis package preserves the canonical manuscript text and numerical results. Clinical illustrations use their stated event, censoring and release conventions. PsA time remains in the stored units.\n")
(out / "PACKAGE_MANIFEST.json").write_text(json.dumps({"date":"2026-11-19", "format":"combined", "pages":88, "main_pages":40, "supplement_pages":48, "files":records},indent=2)+"\n")
archive = out.with_suffix(".zip")
with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as z:
    for path in sorted(out.rglob("*")):
        if path.is_file(): z.write(path, path.relative_to(out))
print(json.dumps({"directory":str(out),"archive":str(archive),"payload_files":len(records)}))
