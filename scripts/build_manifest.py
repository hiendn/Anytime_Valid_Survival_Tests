#!/usr/bin/env python3
"""Record SHA-256 and byte counts for the versioned public payload."""
import hashlib
import json
from pathlib import Path
import subprocess
ROOT = Path(__file__).resolve().parents[1]
paths = subprocess.check_output(["git", "ls-files", "--cached", "--others", "--exclude-standard", "-z"], cwd=ROOT).decode().split("\0")
files = {}
for name in sorted(set(paths)):
    path = ROOT / name
    if not name or name in {"MANIFEST.json", "VERIFICATION.json"} or not path.is_file():
        continue
    if path.is_symlink():
        raise ValueError("Public payload must contain regular files: " + name)
    content = path.read_bytes()
    files[name] = {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}
manifest = {
    "repository": "https://github.com/hiendn/Anytime_Valid_Survival_Tests",
    "manuscript_version": {"date": "2026-11-19", "canonical_manuscript_date": "2026-11-18", "format": "combined", "total_pages": 88, "main_pages": 40, "supplement_pages": 48},
    "scope": "Public current manuscript, scientific inputs, code, results, compact validation and explicitly historical October archive. Excludes this manifest and the top-level aggregate VERIFICATION.json to avoid a checksum cycle.",
    "files": files,
}
(ROOT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(json.dumps({"files": len(files), "bytes": sum(x["bytes"] for x in files.values())}))
