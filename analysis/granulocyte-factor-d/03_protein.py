"""Protein level: complement factor D in sorted human and mouse immune cells.

1. Rieckmann et al. 2017 human immune cell proteome (PRIDE PXD004352, MaxQuant proteinGroups.txt inside
   total.proteomes.single.shot.zip). Steady-state samples. Reverse, contaminant, and site-only groups removed. A protein
   counts as detected in a cell type if its iBAQ is non-zero in at least half of the replicates; its rank is the
   percentile of its mean non-zero iBAQ among the proteins detected in that cell type.
2. Sollberger et al. 2024 neutrophil proteomes (PRIDE PXD044569 human blood; PXD044568 mouse blood, bone marrow, and
   peritoneal neutrophils; Spectronaut protein-group reports). Per group: mean protein-group quantity over replicates
   ("Filtered" and "NaN" count as missing); rank = percentile of that mean among the protein groups quantified in the
   group; plus the number of replicates in which the protein was quantified.

Writes results/protein_long.tsv."""
import re
import zipfile

import numpy as np
import pandas as pd

from common import IN, RES, log

P = IN / "proteomics"
GENES = ["CFD", "CFP", "CSF3R", "MPO", "ELANE", "LTF", "CSF1R", "CD14", "LYZ", "EPX", "PRG2", "CLC", "CPA3", "HDC",
         "CD3E", "MS4A1", "ACTB"]
rows = []

# --- 1. Rieckmann 2017 ---
with zipfile.ZipFile(P / "total.proteomes.single.shot.zip") as z:
    pg = [n for n in z.namelist() if re.search(r"(^|/)proteinGroups\.txt$", n)]
    log("proteinGroups members:", pg)
    if len(pg) != 1:
        raise SystemExit(f"expected one proteinGroups.txt in the zip, found {pg}")
    with z.open(pg[0]) as f:
        hdr = pd.read_csv(f, sep="\t", nrows=0).columns
    ib = [c for c in hdr if re.match(r"iBAQ[ .].+_\d+ \(.+\)$", c)]
    flags = [c for c in hdr if c.replace(".", " ") in ("Reverse", "Potential contaminant", "Only identified by site")]
    gcol = next(c for c in hdr if c.replace(".", " ") == "Gene names")
    log("iBAQ sample columns:", len(ib), "flag columns:", flags)
    with z.open(pg[0]) as f:
        df = pd.read_csv(f, sep="\t", usecols=[gcol] + flags + ib, low_memory=False)
for c in flags:
    df = df[df[c].isna() | (df[c].astype(str) != "+")]
df = df.reset_index(drop=True)
genes = df[gcol].fillna("").astype(str).str.split(";")
log("protein groups after filters:", len(df))
groups = {}
for c in ib:
    m = re.match(r"iBAQ[ .](.+)_(\d+) \((.+)\)$", c)
    groups.setdefault((m.group(1), m.group(3)), []).append(c)
log("cell type x state groups:", len(groups), sorted({s for _, s in groups}))
for (ct, state), cols in sorted(groups.items()):
    if state != "steady-state":
        continue
    mat = df[cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    detfrac = (mat > 0).mean(axis=1)
    det = detfrac >= 0.5
    mean = mat.where(mat > 0).mean(axis=1)
    rank = mean[det].rank(pct=True, method="average")
    for g in GENES:
        idx = df.index[genes.apply(lambda names: g in names)]
        if len(idx) == 0:
            rows.append(dict(dataset="Rieckmann 2017 proteome", species="human", celltype=ct, gene=g, n_rep=len(cols),
                             n_quantified=0, value=np.nan, pct_rank=np.nan, n_detected=int(det.sum()), in_report=False))
            continue
        i = max(idx, key=lambda k: (detfrac[k], mean[k] if pd.notna(mean[k]) else -1))
        rows.append(dict(dataset="Rieckmann 2017 proteome", species="human", celltype=ct, gene=g, n_rep=len(cols),
                         n_quantified=int((mat.loc[i] > 0).sum()), value=float(mean[i]) if pd.notna(mean[i]) else 0.0,
                         pct_rank=float(rank[i]) if i in rank.index else np.nan, n_detected=int(det.sum()), in_report=True))

# --- 2. Sollberger 2024 ---
for fn, sp in [("20220720_093401_human_blood_neutrophils_hybrid_library_v16_Report.xls", "human"),
               ("20220719_124908_mouse_BM_blood_peri_neutrophils_hybrid_library_v16_Report.xls", "mouse")]:
    t = pd.read_csv(P / fn, sep="\t", low_memory=False)
    q = [c for c in t.columns if c.endswith("PG.Quantity")]
    for c in q:
        t[c] = pd.to_numeric(t[c].replace({"Filtered": np.nan, "NaN": np.nan}), errors="coerce")
    sym = t["PG.Genes"].astype(str).str.split(";").str[0].str.upper()
    grp = {}
    for c in q:
        m = re.search(r"AH-([A-Za-z]+)-\d", c)
        grp.setdefault(m.group(1), []).append(c)
    names = {"HN": "blood neutrophils", "Blood": "blood neutrophils", "Bone": "bone marrow neutrophils",
             "Peri": "peritoneal neutrophils"}
    log(f"Sollberger {sp}: {len(t)} protein groups; groups {dict((k, len(v)) for k, v in grp.items())}")
    for g, cols in grp.items():
        mean = t[cols].mean(axis=1, skipna=True)
        nq = t[cols].notna().sum(axis=1)
        ok = mean.notna()
        rank = mean[ok].rank(pct=True, method="average")
        for gene in GENES:
            idx = t.index[sym == gene]
            base = dict(dataset="Sollberger 2024 neutrophil proteome", species=sp, celltype=names[g], gene=gene,
                        n_rep=len(cols), n_detected=int(ok.sum()))
            if len(idx) == 0:
                rows.append(dict(base, n_quantified=0, value=np.nan, pct_rank=np.nan, in_report=False))
                continue
            i = idx[0]
            rows.append(dict(base, n_quantified=int(nq[i]), value=float(mean[i]) if ok[i] else np.nan,
                             pct_rank=float(rank[i]) if ok[i] else np.nan, in_report=True))

R = pd.DataFrame(rows)
R.to_csv(RES / "protein_long.tsv", sep="\t", index=False, float_format="%.6g")
log("wrote protein_long.tsv", R.shape)
pd.set_option("display.width", 200)
log(R[R.gene == "CFD"].to_string())
