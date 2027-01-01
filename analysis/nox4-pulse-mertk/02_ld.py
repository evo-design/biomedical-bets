#!/usr/bin/env python3
"""Step 2: linkage disequilibrium between the lead variants (Ensembl REST, 1000 Genomes phase 3 Europeans).
Reads the cached JSON responses written by fetch_data.sh; writes results/ld.tsv. Runs in seconds."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "nox4-pulse-mertk" / "dl" / "ensembl"
RES = Path(__file__).resolve().parent / "results"
rows = []
for f in sorted(DL.glob("ld_*.json")):
    d = json.loads(f.read_text())
    if len(d) != 1:
        sys.exit(f"ERROR: expected one LD record in {f}, found {len(d)}")
    r = d[0]
    rows.append((r["variation1"], r["variation2"], float(r["r2"]), float(r["d_prime"]), r["population_name"]))
t = pd.DataFrame(rows, columns=["variant1", "variant2", "r2", "d_prime", "population"]).sort_values(["variant1", "variant2"])
t.to_csv(RES / "ld.tsv", sep="\t", index=False)
print(t.to_string(index=False))
