"""Compare two directories of region extracts written by 00_extract_regions.py (decompressed text, line by line).

    python3 check_extract.py <dir_a> <dir_b>

Prints one line per file and exits with status 1 if any file is missing from <dir_b> or differs.
"""
import gzip
import sys
from pathlib import Path

a, b = Path(sys.argv[1]), Path(sys.argv[2])
files = sorted(a.glob("*.tsv.gz"))
if not files:
    raise SystemExit(f"no extracts in {a}")
bad = 0
for f in files:
    g = b / f.name
    if not g.exists():
        print(f"MISSING {g}")
        bad += 1
        continue
    la, lb = gzip.open(f, "rt").read().split("\n"), gzip.open(g, "rt").read().split("\n")
    same = la == lb
    bad += not same
    print(f"{'same' if same else 'DIFFERENT'} {f.name} lines {len(la) - 2} vs {len(lb) - 2}")
sys.exit(1 if bad else 0)
