#!/usr/bin/env python3
"""Step 01: convert the public inputs into compact tables for step 02.

Inputs (see fetch_data.sh):
  PUBLIC/data/biogrid_orcs/screens/   BioGRID ORCS 2.0.19 index and the 222 Billmann et al. 2026 query screens
  DATA/pafah1b2-garp/dl/billmann/     Billmann et al. 2026 Data S1, S4, S5 and S17 (xlsx)
Outputs (DATA/pafah1b2-garp/extract/):
  orcs_long.parquet        one row per (ORCS screen, library gene): qGI score, FDR, hit flag
  orcs_screens.tsv         the 222 query screens: ORCS id, query gene, screen notes
  s4_<sheet>.parquet       the four wide matrices of Data S4 (genes x screens): wt_lfc, queries_lfc, qGI_scores, qGI_FDR
  s1_screens.tsv           Data S1 query screen table
  s5_vps52_consensus.tsv   Data S5 VPS52 replicate consensus profile
  s17_suppression.parquet  Data S17 suppression table
The xlsx files are streamed with openpyxl in read-only mode. Fails loudly on missing files, sheets or columns.
"""
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

ORCS = PUBLIC / "data" / "biogrid_orcs" / "screens"
DL = DATA / "pafah1b2-garp" / "dl" / "billmann"
OUT = DATA / "pafah1b2-garp" / "extract"
OUT.mkdir(parents=True, exist_ok=True)
PMID = "42049019"  # Billmann et al. 2026, Cell


def read_sheet(path, sheet=None):
    """Stream one worksheet into a DataFrame (first row is the header)."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet] if sheet is not None else wb.worksheets[0]
    it = ws.iter_rows(values_only=True)
    hdr = list(next(it))
    while hdr and hdr[-1] is None:
        hdr.pop()
    rows = [r[:len(hdr)] for r in it if r is not None and any(x is not None for x in r)]
    wb.close()
    return pd.DataFrame(rows, columns=[str(h) for h in hdr])


# ---------------------------------------------------------------- BioGRID ORCS: the 222 query-knockout screens
idx = pd.read_csv(ORCS / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt", sep="\t", low_memory=False)
bill = idx[idx["SOURCE_ID"].astype(str) == PMID].copy()
mut = bill[bill["CONDITION_NAME"].astype(str).str.startswith("Mutation:")].copy()
print(f"ORCS screens from PubMed {PMID}: {len(bill)}; query-mutation screens: {len(mut)}")
if len(mut) != 222:
    raise RuntimeError(f"expected 222 query-mutation screens, found {len(mut)}")
mut["query"] = mut["CONDITION_NAME"].str.replace("Mutation: ", "", regex=False).str.split(" ").str[0]
if mut["query"].duplicated().any():
    raise RuntimeError("duplicate query genes among ORCS screens")
mut = mut.rename(columns={"#SCREEN_ID": "orcs_id"})
mut[["orcs_id", "query", "CONDITION_NAME", "NOTES"]].sort_values("orcs_id").to_csv(
    OUT / "orcs_screens.tsv", sep="\t", index=False)

parts = []
for sid, q in zip(mut["orcs_id"], mut["query"]):
    fps = sorted(ORCS.glob(f"BIOGRID-ORCS-SCREEN_{sid}-*.screen.tab.txt"))
    if len(fps) != 1:
        raise RuntimeError(f"ORCS screen {sid}: expected one file, found {fps}")
    df = pd.read_csv(fps[0], sep="\t", low_memory=False, dtype=str)
    for c in ("OFFICIAL_SYMBOL", "SCORE.1", "SCORE.2", "HIT"):
        if c not in df.columns:
            raise RuntimeError(f"ORCS screen {sid} lacks column {c}")
    d = pd.DataFrame({
        "orcs_id": int(sid), "query": q, "gene": df["OFFICIAL_SYMBOL"].str.strip(),
        "entrez": df["IDENTIFIER_ID"].astype(str) if "IDENTIFIER_ID" in df.columns else "",
        "qgi": pd.to_numeric(df["SCORE.1"], errors="coerce"),
        "fdr": pd.to_numeric(df["SCORE.2"], errors="coerce"),
        "hit": df["HIT"].astype(str),
    })
    n_bad = int(d["qgi"].isna().sum())
    if n_bad:
        print(f"WARNING: ORCS screen {sid} ({q}): {n_bad} rows without a numeric qGI are dropped")
    d = d.dropna(subset=["qgi"])
    if d.empty:
        raise RuntimeError(f"ORCS screen {sid} has no scores")
    parts.append(d)
orcs = pd.concat(parts, ignore_index=True).sort_values(["orcs_id", "gene", "entrez"]).reset_index(drop=True)
orcs.to_parquet(OUT / "orcs_long.parquet", index=False)
print(f"ORCS long table: {len(orcs)} rows, {orcs['gene'].nunique()} symbols")

# ---------------------------------------------------------------- Data S1, S5, S17
s1 = read_sheet(DL / "File_S1.xlsx")
s1 = s1.loc[:, [c for c in s1.columns if c != "None"]]
s1.to_csv(OUT / "s1_screens.tsv", sep="\t", index=False)
print("S1:", s1.shape)

s5 = read_sheet(DL / "File_S5.xlsx", "VPS52 consensus profile")
s5.to_csv(OUT / "s5_vps52_consensus.tsv", sep="\t", index=False)
print("S5 VPS52 consensus:", s5.shape)

s17 = read_sheet(DL / "File_S17.xlsx")
S17_NUM = ["qGI_score", "FDR", "Library_SMF_minimal", "Library_SMF_rich", "Query_SMF_minimal", "Query_SMF_rich",
           "Suppression score"]
for c in s17.columns:
    if c in S17_NUM:
        s17[c] = pd.to_numeric(s17[c], errors="raise").astype(np.float64)
    else:
        s17[c] = s17[c].astype(str)
s17.to_parquet(OUT / "s17_suppression.parquet", index=False)
print("S17:", s17.shape, list(s17.columns))

# ---------------------------------------------------------------- Data S4: the four wide matrices
for sheet in ("wt_lfc", "queries_lfc", "qGI_scores", "qGI_FDR"):
    df = read_sheet(DL / "File_S4.xlsx", sheet)
    if df.columns[0] != "Gene.symbol":
        raise RuntimeError(f"S4 {sheet}: first column is {df.columns[0]}")
    genes = df["Gene.symbol"].astype(str)
    num = df.drop(columns=["Gene.symbol"]).apply(pd.to_numeric, errors="coerce").astype(np.float64)
    num.insert(0, "gene", genes)
    num.to_parquet(OUT / f"s4_{sheet}.parquet", index=False)
    print(f"S4 {sheet}: {num.shape[0]} genes x {num.shape[1] - 1} screens")
print("done")
