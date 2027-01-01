"""Step 1: write the protein tables of Daly et al. 2023 (Supplementary Data 1, raw, and 2, normalized) to TSV.
Each sheet has six header rows; data start on row 7. Columns are kept in their published order and named c0, c1, ...
with the header rows saved alongside (daly_<kind>_header.tsv). Slow only because the workbooks are large (minutes)."""
import gzip
import csv
import sys
from pathlib import Path

import openpyxl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, TABLES  # noqa: E402

TABLES.mkdir(parents=True, exist_ok=True)
for kind, fn in [("normalised", "41467_2023_38719_MOESM4_ESM.xlsx"), ("raw", "41467_2023_38719_MOESM3_ESM.xlsx")]:
    wb = openpyxl.load_workbook(DL / "daly" / fn, read_only=True, data_only=True)
    sheet = [s for s in wb.sheetnames if s.startswith("Table S")]
    assert len(sheet) == 1, wb.sheetnames
    rows = wb[sheet[0]].iter_rows(values_only=True)
    hdr = [list(next(rows)) for _ in range(6)]
    ncol = max(len(h) for h in hdr)
    with open(TABLES / f"daly_{kind}_header.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["col"] + [f"row{k}" for k in range(6)])
        for i in range(ncol):
            w.writerow([f"c{i}"] + ["" if i >= len(h) or h[i] is None else str(h[i]) for h in hdr])
    n = 0
    with gzip.open(TABLES / f"daly_{kind}.tsv.gz", "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([f"c{i}" for i in range(ncol)])
        for r in rows:
            r = list(r) + [None] * (ncol - len(r))
            w.writerow(["" if v is None else v for v in r])
            n += 1
    print(kind, sheet[0], "rows", n, "cols", ncol)
