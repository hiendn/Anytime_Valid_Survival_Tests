#!/usr/bin/env python3
"""Create a compact manuscript package with every R figure source and input."""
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
files = [ROOT / n for n in ["main.tex", "supplement.tex", "build.sh", "Reproduce_Figures.R", "Clinical_Figures.R"]]
files += sorted(x for x in (ROOT / "tables").rglob("*") if x.is_file())
files += sorted(x for x in (ROOT / "figures").rglob("*") if x.is_file())
records = {}
for src in files:
    rel = src.relative_to(ROOT)
    dest = out / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    records[str(rel)] = {"bytes": src.stat().st_size, "sha256": hashlib.sha256(src.read_bytes()).hexdigest()}
(out / "README.md").write_text("# Combined manuscript and R figures\n\nSelect main.tex as the Overleaf main document and compile with pdfLaTeX. It includes supplement.tex and builds one 85-page PDF. The figure PDFs are generated in base R; figures/ contains one matching R source per included PDF, the shared helper and all compact CSV inputs. Overleaf compiles the supplied PDFs; regenerate them locally with R and upload the changed PDFs after editing their R sources. See figures/README.md for commands.\n\nRun Rscript --vanilla Reproduce_Figures.R to generate all seven into build/figures/. Run bash build.sh to compile the manuscript. No raw simulation rerun or Python dependency is needed for these plots.\n")
(out / "PACKAGE_MANIFEST.json").write_text(json.dumps({"format":"combined", "pages":85, "files":records},indent=2)+"\n")
archive = out.with_suffix(".zip")
with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as z:
    for path in sorted(out.rglob("*")):
        if path.is_file(): z.write(path, path.relative_to(out))
print(json.dumps({"directory":str(out),"archive":str(archive),"payload_files":len(records)}))
