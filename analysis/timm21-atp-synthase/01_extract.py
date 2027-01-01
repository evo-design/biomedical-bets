#!/usr/bin/env python3
"""Extract the screen values used by this bet from the public files into small tables.

Reads (see fetch_data.sh):
  BioGRID ORCS 2.0.19: HAP1 wild-type screen 2548 and the 222 HAP1 query screens of Billmann et al. 2026,
    the seven K562 respiratory-chain inhibitor screens of To et al. 2019, the K562 galactose screen of
    Arroyo et al. 2016 and the NALM-6 mubritinib screen of Baccelli et al. 2019
  DepMap 24Q4 CRISPRGeneEffect and Model
  Billmann et al. 2026 File S17 (suppression scores); MitoCarta3.0 genes and pathways
Writes to DATA/timm21-atp-synthase/extract/. Genes are keyed by Entrez gene ID throughout.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "timm21-atp-synthase"
ORCS = PUBLIC / "data/biogrid_orcs/screens"
DEP = PUBLIC / "data/depmap_24q4"
DL = DATA / SLUG / "dl"
OUT = DATA / SLUG / "extract"
OUT.mkdir(parents=True, exist_ok=True)
GZ1 = {"method": "gzip", "compresslevel": 1, "mtime": 0}   # fast, deterministic gzip output

BILLMANN_PMID = "42049019"
WT_SCREEN = 2548
TO2019 = {1364: "Antimycin", 1367: "Antimycin + oligomycin", 1368: "Chloramphenicol", 1369: "Ethidium bromide",
          1370: "Metformin", 1371: "Oligomycin", 1372: "Piericidin A"}
ARROYO = 1203
BACCELLI = 2002


def load(sid):
    f = ORCS / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt"
    df = pd.read_csv(f, sep="\t", low_memory=False, na_values=["-"],
                     dtype={"IDENTIFIER_ID": str, "OFFICIAL_SYMBOL": str, "HIT": str})
    bad = df["IDENTIFIER_TYPE"] != "ENTREZ_GENE"
    if bad.any():  # a few rows per screen are AMBIGUOUS or UNKNOWN in BioGRID (no Entrez ID); they are dropped
        if sid in (WT_SCREEN, 2695, 1371, ARROYO, BACCELLI):
            print(f"WARNING screen {sid}: dropping {int(bad.sum())} rows without an Entrez ID "
                  f"({', '.join(df.loc[bad, 'OFFICIAL_SYMBOL'].astype(str).head(5))}, ...)", file=sys.stderr)
        df = df[~bad].copy()
    for c in ["SCORE.1", "SCORE.2", "SCORE.3", "SCORE.4"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    dup = df["IDENTIFIER_ID"].duplicated()
    if dup.any():
        print(f"WARNING screen {sid}: {int(dup.sum())} duplicated Entrez IDs, keeping the first", file=sys.stderr)
        df = df[~dup]
    df["entrez"] = df["IDENTIFIER_ID"].astype(int)
    return df.set_index("entrez")


idx = pd.read_csv(ORCS / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt", sep="\t", low_memory=False, dtype=str)
idx["sid"] = idx["#SCREEN_ID"].astype(int)

# ------------------------------------------------------------------ Billmann et al. 2026 HAP1 screens
bill = idx[idx["SOURCE_ID"] == BILLMANN_PMID].copy()
qrows = bill[bill["sid"] != WT_SCREEN].copy()
qrows["query"] = qrows["CONDITION_NAME"].str.extract(r"^Mutation:\s*(\S+)\s+\(")[0]
if qrows["query"].isna().any() or qrows["query"].duplicated().any():
    raise ValueError("could not parse a unique query gene for every Billmann screen")
qrows = qrows.sort_values("sid")
print(f"Billmann query screens: {len(qrows)}")

wt = load(WT_SCREEN)
SYM = {}  # Entrez ID -> BioGRID official symbol (first seen)


def add_symbols(d):
    for e, s in zip(d.index, d["OFFICIAL_SYMBOL"]):
        SYM.setdefault(int(e), s)


add_symbols(wt)
qgi, fdr = {}, {}
for _, r in qrows.iterrows():
    d = load(r["sid"])
    qgi[r["query"]] = d["SCORE.1"]
    fdr[r["query"]] = d["SCORE.2"]
    add_symbols(d)
Q = pd.DataFrame(qgi).sort_index()
F = pd.DataFrame(fdr).sort_index()
Q.index.name = F.index.name = "entrez"
Q.round(6).to_csv(OUT / "billmann_qgi.tsv.gz", sep="\t", compression=GZ1)
F.to_csv(OUT / "billmann_fdr.tsv.gz", sep="\t", float_format="%.6g", compression=GZ1)
qrows[["sid", "query", "CONDITION_NAME"]].rename(columns={"sid": "screen_id", "CONDITION_NAME": "condition"}) \
    .to_csv(OUT / "billmann_queries.tsv", sep="\t", index=False)
print(f"qGI matrix {Q.shape}")

# ------------------------------------------------------------------ To et al. 2019 K562 inhibitor screens
to = {}
for sid, name in TO2019.items():
    d = load(sid)
    to[(name, "dz")] = d["SCORE.1"]
    to[(name, "hit")] = d["HIT"]
    add_symbols(d)
T = pd.DataFrame(to).sort_index()
T.columns = [f"{a}|{b}" for a, b in T.columns]
T.index.name = "entrez"
T.to_csv(OUT / "to2019.tsv.gz", sep="\t", compression=GZ1)
crit = idx.loc[idx["sid"] == 1371, "SIGNIFICANCE_CRITERIA"].iloc[0]
print("To 2019 hit criterion:", crit)

# ------------------------------------------------------------------ Arroyo et al. 2016 galactose; Baccelli et al. 2019
a = load(ARROYO)[["OFFICIAL_SYMBOL", "SCORE.1", "SCORE.2", "HIT"]]
a.columns = ["symbol", "rank", "p", "hit"]
a.to_csv(OUT / "arroyo_galactose.tsv.gz", sep="\t", compression=GZ1)
b = load(BACCELLI)[["OFFICIAL_SYMBOL", "SCORE.1", "SCORE.2", "SCORE.3", "HIT"]]
b.columns = ["symbol", "ranks_score", "p", "fdr", "hit"]
b.to_csv(OUT / "baccelli_mubritinib.tsv.gz", sep="\t", compression=GZ1)

# ------------------------------------------------------------------ DepMap 24Q4
ge = pd.read_csv(DEP / "CRISPRGeneEffect.csv", index_col=0)
ent = [int(re.search(r"\((\d+)\)$", c).group(1)) for c in ge.columns]
dsym = [c.split(" (")[0] for c in ge.columns]
ge.columns = ent
model = pd.read_csv(DEP / "Model.csv", dtype=str)
k562 = model.loc[model["StrippedCellLineName"].str.upper() == "K562", "ModelID"].tolist()
k562 = [m for m in k562 if m in ge.index]
if len(k562) != 1:
    raise ValueError(f"expected one K562 model in CRISPRGeneEffect, found {k562}")
dep = pd.DataFrame({"depmap_symbol": dsym, "dep_median": ge.median(axis=0).values,
                    # share of the lines that screened the gene (NaN entries are not screens)
                    "dep_frac_lt_m0.5": ((ge < -0.5).sum(axis=0) / ge.notna().sum(axis=0)).values,
                    "dep_n_lines": ge.notna().sum(axis=0).values,
                    "k562_effect": ge.loc[k562[0]].values}, index=pd.Index(ent, name="entrez")).sort_index()
dep.to_csv(OUT / "depmap_summary.tsv.gz", sep="\t", float_format="%.6g", compression=GZ1)
print(f"DepMap: {ge.shape[0]} lines x {ge.shape[1]} genes; K562 = {k562[0]}")

# ------------------------------------------------------------------ MitoCarta3.0
mc = {}
with open(DL / "mitocarta/human.mitocarta3.0.fasta.txt") as fh:
    for line in fh:
        if line.startswith(">"):
            parts = [x for x in line[1:].strip().split("\t") if x]
            gid = re.sub(r"(?i)^GeneID:", "", parts[1])
            if not gid.isdigit():  # one entry carries an Ensembl ID instead of an Entrez ID
                print(f"WARNING MitoCarta3.0 entry without an Entrez ID skipped: {parts}", file=sys.stderr)
                continue
            mc[int(gid)] = parts[2]
mito = pd.DataFrame({"mitocarta_symbol": pd.Series(mc)}).sort_index()
mito.index.name = "entrez"
rows = [l.rstrip("\n").split("\t") for l in open(DL / "mitocarta/human.mitopathways3.0.gmx.txt")]
width = len(rows[0])
cols = list(zip(*[r + [""] * (width - len(r)) for r in rows]))
msym2e = {s: e for e, s in mc.items()}
path = []
for c in cols:
    for s in c[2:]:
        if s:
            if s not in msym2e:
                print(f"WARNING MitoPathways symbol {s} ({c[0]}) not in the MitoCarta3.0 FASTA", file=sys.stderr)
                continue
            path.append({"pathway": c[0], "hierarchy": c[1], "entrez": msym2e[s], "symbol": s})
pd.DataFrame(path).sort_values(["pathway", "entrez"]).to_csv(OUT / "mitopathways.tsv", sep="\t", index=False)
mito.to_csv(OUT / "mitocarta.tsv", sep="\t")
print(f"MitoCarta3.0 genes: {len(mito)}")

# ------------------------------------------------------------------ Billmann File S17
s17 = pd.read_excel(DL / "billmann/File_S17.xlsx", sheet_name="Suppression scores")
s17.to_csv(OUT / "billmann_s17.tsv.gz", sep="\t", index=False, compression=GZ1)
print(f"File S17 rows: {len(s17)}")

# In screen 2548, SCORE.1 and SCORE.3 are the single-mutant log2 fold changes in minimal and rich medium (they
# equal Library_SMF_minimal and Library_SMF_rich in File S17; checked in 02_analysis.py).
genes = pd.DataFrame({"symbol": pd.Series(SYM)}).sort_index()
genes.index.name = "entrez"
genes["smf_minimal"] = wt["SCORE.1"]
genes["smf_rich"] = wt["SCORE.3"]
genes["hap1_essential"] = wt["HIT"].reindex(genes.index).eq("YES")
genes["query_screen"] = genes["symbol"].isin(set(Q.columns))
genes.to_csv(OUT / "genes.tsv", sep="\t")
print("done")
