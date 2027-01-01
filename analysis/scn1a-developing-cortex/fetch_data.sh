#!/usr/bin/env bash
# Run from the repository root. Fetch only filtered matrices and the named UCSC rows.
set -euo pipefail
python3 - <<'PY'
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, "shared")
from paths import DATA, REPO

slug = "scn1a-developing-cortex"
raw = DATA / slug
raw.mkdir(parents=True, exist_ok=True)
with (REPO / "analysis" / slug / "sources.tsv").open() as manifest:
    for row in csv.DictReader(manifest, delimiter="\t"):
        target = raw / row["file"]
        temp = target.with_name(target.name + ".part")
        if not target.exists():
            url, _, gene = row["url"].partition("#")
            command = ["curl", "-fsSL", "--retry", "3", "--connect-timeout", "30"]
            if gene:
                index = json.loads((raw / "vel.exprMatrix.json").read_text())
                pos, size = index[gene]
                command += ["--range", f"{pos}-{pos+size-1}", "--max-filesize", str(size)]
            subprocess.run([*command, url, "-o", str(temp)], check=True)
        source = target if target.exists() else temp
        with source.open("rb") as handle:
            actual = hashlib.file_digest(handle, "sha256").hexdigest()
        if actual != row["sha256"]:
            sys.exit(f"Unexpected SHA-256 for {source}: {actual}")
        if source == temp:
            temp.replace(target)
PY
