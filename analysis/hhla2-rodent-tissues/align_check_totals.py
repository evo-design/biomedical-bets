"""Check that every run streamed exactly ENA's read count and produced an alignment file.
Usage: align_check_totals.py <runs.tsv> <align dir> <ena dir>"""
import sys
from pathlib import Path

import pandas as pd

runs, out, ena = pd.read_csv(sys.argv[1], sep="\t"), Path(sys.argv[2]), Path(sys.argv[3])
counts = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(ena.glob("*.tsv"))]).set_index("run_accession").read_count
bad = []
for r in runs.itertuples():
    d = out / r.cohort.lower()
    n = int(float((d / f"{r.label}.nreads").read_text().strip()))
    if n != int(counts[r.run]):
        bad.append(f"{r.cohort} {r.label} {r.run}: streamed {n}, ENA {int(counts[r.run])}")
    if not (d / f"{r.label}.sam").exists():
        bad.append(f"{r.cohort} {r.label}: no alignment file")
    print(r.cohort, r.label, r.run, n, int(counts[r.run]))
if bad:
    raise SystemExit("read totals do not match ENA:\n" + "\n".join(bad))
print("all", len(runs), "runs match ENA read counts")
