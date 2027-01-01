"""Step 1: write the three supplementary sheets of Pietzner et al. 2026 that this analysis reads to TSV.

Reads  DATA/ninj1-small-proteins/dl/pietzner/41588_2026_2697_MOESM4_ESM.xlsx (Supplementary Tables of the study)
Writes DATA/ninj1-small-proteins/tables/ST1.tsv, ST9.tsv, ST11.tsv with the column-name row as header
(the sheets carry a title, a legend and a blank row above the column names).
"""
import pandas as pd

from common import TABLES, XLSX

TABLES.mkdir(parents=True, exist_ok=True)
FIRST_COL = {"ST1": "prot.id", "ST9": "Seer ID", "ST11": "ID"}

book = pd.ExcelFile(XLSX, engine="openpyxl")
for sheet, first in FIRST_COL.items():
    raw = pd.read_excel(book, sheet_name=sheet, header=None, dtype=str)
    hdr = [i for i in range(10) if raw.iloc[i, 0] == first]
    if len(hdr) != 1:
        raise ValueError(f"{sheet}: column-name row starting with {first!r} not found in the first 10 rows")
    h = hdr[0]
    df = raw.iloc[h + 1:].copy()
    df.columns = raw.iloc[h].tolist()
    df = df.dropna(how="all").reset_index(drop=True)
    if df.empty:
        raise ValueError(f"{sheet}: no data rows")
    df.to_csv(TABLES / f"{sheet}.tsv", sep="\t", index=False)
    print(f"{sheet}: {len(df)} rows, {df.shape[1]} columns -> {TABLES / (sheet + '.tsv')}")
