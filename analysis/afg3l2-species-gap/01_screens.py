#!/usr/bin/env python3
"""Scale AFG3L2 (and mouse Afg3l1) knockout scores across human, monkey, and mouse CRISPR screens.

Every screen is rescaled so that the median Hart et al. 2017 nonessential gene (NEGv1) scores 0 and the median
core-essential gene (CEGv2) scores 1, after mapping mouse genes to human through MGI one-to-one homology classes.
Sanger Project Score lines are also scaled with DepMap's Achilles control genes, and DepMap Chronos scores are used
both as published (negated, so 1 is the median common-essential gene) and rescaled with the Hart genes.

Writes results/: per_screen.tsv, dataset_summary.tsv, depmap_afg3l2.tsv, sanger_afg3l2.tsv, screen_qc.tsv,
gene_medians.tsv (per-gene human and mouse medians), background.tsv.
"""
import math
import re
import numpy as np
import pandas as pd
from common import (DATA, ORCS, RES, MOUSE, HUMAN_TKO, VERO, GENE, AFG3L1_MOUSE_ENTREZ, THRESH, SCORE_TYPE)

RES.mkdir(exist_ok=True)
DM = DATA / "depmap"

# ---------------------------------------------------------------- MGI one-to-one homology
hom = pd.read_csv(DATA / "mgi/HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hom.columns = [c.strip() for c in hom.columns]
rows = []
for _, g in hom.groupby("DB Class Key"):
    h = g[g["NCBI Taxon ID"] == "9606"]; m = g[g["NCBI Taxon ID"] == "10090"]
    if len(h) == 1 and len(m) == 1:
        rows.append((h.Symbol.iloc[0], int(h["EntrezGene ID"].iloc[0]), m.Symbol.iloc[0], int(m["EntrezGene ID"].iloc[0])))
orth = pd.DataFrame(rows, columns=["hsym", "hent", "msym", "ment"])
assert len(orth) > 15000, f"orthology table too small: {len(orth)}"
m2h = dict(zip(orth.ment, orth.hent)); sym2h = dict(zip(orth.hsym, orth.hent)); h2sym = dict(zip(orth.hent, orth.hsym))
GENT = sym2h[GENE]
print("MGI 1:1 pairs", len(orth), "AFG3L2 entrez", GENT, flush=True)

# ---------------------------------------------------------------- reference genes
ceg = set(pd.read_csv(DATA / "hart/CEGv2.txt", sep="\t").ENTREZ_ID.dropna().astype(int))
neg = set(pd.read_csv(DATA / "hart/NEGv1.txt", sep="\t").ENTREZ_ID.dropna().astype(int))
def entrez_list(p):
    return set(pd.read_csv(p).iloc[:, 0].str.extract(r"\((\d+)\)")[0].astype(int))
def symbol_list(p):
    return set(pd.read_csv(p).iloc[:, 0].str.replace(r" \(\d+\)", "", regex=True))
dce = entrez_list(DM / "CRISPRInferredCommonEssentials.csv")
print("CEGv2", len(ceg), "NEGv1", len(neg), "DepMap common essentials", len(dce), flush=True)

def scale(s, E, N):
    e = s[s.index.isin(E)].dropna(); n = s[s.index.isin(N)].dropna()
    if len(e) < 50 or len(n) < 50:
        raise SystemExit(f"too few reference genes: {len(e)} {len(n)}")
    me, mn = e.median(), n.median()
    return (s - mn) / (me - mn), me, mn, len(e), len(n)

ORCS_INDEX = {}


def check_score_type(org, sid, col):
    """Stop unless column SCORE.<col> of screen <sid> carries the score type named in common.SCORE_TYPE."""
    if org not in ORCS_INDEX:
        ORCS_INDEX[org] = pd.read_csv(ORCS / org / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt", sep="\t",
                                      dtype=str).set_index("#SCREEN_ID")
    got = ORCS_INDEX[org].at[str(sid), f"SCORE.{col}_TYPE"]
    want = SCORE_TYPE.get(sid, "Bayes Factor")
    if got != want:
        raise SystemExit(f"screen {sid}: SCORE.{col} is {got!r} in the ORCS index, expected {want!r}")


def read_orcs(org, sid, col, transform=None):
    check_score_type(org, sid, col)
    f = ORCS / org / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt"
    x = pd.read_csv(f, sep="\t", dtype=str)
    ok = x.IDENTIFIER_ID.str.fullmatch(r"\d+")
    if (~ok).sum():
        print(f"WARNING screen {sid}: {(~ok).sum()} non-numeric identifiers dropped", flush=True)
    x = x[ok]
    s = pd.Series(pd.to_numeric(x[f"SCORE.{col}"], errors="coerce").values, index=x.IDENTIFIER_ID.astype(int))
    s = s[~s.index.duplicated()].dropna()
    if transform == "neglog10":
        s = -np.log10(s.clip(lower=1e-300))
    if len(s) == 0:
        raise SystemExit(f"screen {sid}: no scores")
    return s

recs, qc, mouse_scaled, human_tko = [], [], {}, {}
# ---------------------------------------------------------------- mouse screens
for sid, (line, panel, col, tr) in MOUSE.items():
    s = read_orcs("mus_musculus", sid, col, tr)
    hs = s[s.index.isin(m2h)].copy(); hs.index = [m2h[i] for i in hs.index]
    hs = hs[~hs.index.duplicated()]
    sc, me, mn, ne, nn = scale(hs, ceg, neg)
    qc.append(dict(screen=sid, line=line, panel=panel, n_genes=len(hs), n_ceg=ne, n_neg=nn,
                   heldout_common_essential_median=round(sc[sc.index.isin(dce - ceg)].median(), 3)))
    mouse_scaled[sid] = sc
    recs.append(dict(panel=panel, screen=sid, line=line, gene=GENE, scaled=sc.get(GENT, np.nan), raw=hs.get(GENT, np.nan)))
    raw1 = s.get(AFG3L1_MOUSE_ENTREZ, np.nan)   # Afg3l1: no human partner, scaled with the same reference medians
    recs.append(dict(panel=panel, screen=sid, line=line, gene="Afg3l1", scaled=(raw1 - mn) / (me - mn), raw=raw1))

# ---------------------------------------------------------------- human TKO screens
for sid, line in HUMAN_TKO.items():
    s = read_orcs("homo_sapiens", sid, 1)
    sc, me, mn, ne, nn = scale(s, ceg, neg)
    qc.append(dict(screen=sid, line=line, panel="human_TKO", n_genes=len(s), n_ceg=ne, n_neg=nn,
                   heldout_common_essential_median=round(sc[sc.index.isin(dce - ceg)].median(), 3)))
    human_tko[sid] = sc
    recs.append(dict(panel="human_TKO", screen=sid, line=line, gene=GENE, scaled=sc.get(GENT, np.nan), raw=s.get(GENT, np.nan)))

# ---------------------------------------------------------------- Vero (African green monkey), official symbols
check_score_type("chlorocebus_sabaeus", VERO, 1)
v = pd.read_csv(ORCS / "chlorocebus_sabaeus" / f"BIOGRID-ORCS-SCREEN_{VERO}-2.0.19.screen.tab.txt", sep="\t", dtype=str)
vs = pd.Series(pd.to_numeric(v["SCORE.1"], errors="coerce").values, index=v.OFFICIAL_SYMBOL.str.upper())
vs = vs[~vs.index.duplicated()].dropna()
vs.index = [sym2h.get(x, -1) for x in vs.index]
vs = vs[vs.index != -1]; vs = vs[~vs.index.duplicated()]
vsc, me, mn, ne, nn = scale(vs, ceg, neg)
qc.append(dict(screen=VERO, line="Vero E6", panel="Vero_TKOv3", n_genes=len(vs), n_ceg=ne, n_neg=nn,
               heldout_common_essential_median=round(vsc[vsc.index.isin(dce - ceg)].median(), 3)))
recs.append(dict(panel="Vero_TKOv3", screen=VERO, line="Vero E6", gene=GENE, scaled=vsc.get(GENT, np.nan), raw=vs.get(GENT, np.nan)))

# ---------------------------------------------------------------- Sanger Project Score (BAGEL Bayes factors)
sg_raw = pd.read_csv(DATA / "sanger/02a_BayesianFactors.tsv", sep="\t", index_col=0)
achE = symbol_list(DM / "AchillesCommonEssentialControls.csv"); achN = symbol_list(DM / "AchillesNonessentialControls.csv")
e = sg_raw.loc[sg_raw.index.isin(achE)].median(); n = sg_raw.loc[sg_raw.index.isin(achN)].median()
sg_ach = (sg_raw - n) / (e - n)
sg = sg_raw.copy(); sg.index = [sym2h.get(x, -1) for x in sg.index]
sg = sg[sg.index != -1]; sg = sg[~sg.index.duplicated()]
sang = pd.DataFrame({c: scale(sg[c].dropna(), ceg, neg)[0] for c in sg.columns})
pd.DataFrame({"line": sang.columns, "scaled_hart": sang.loc[GENT].values,
              "scaled_achilles": sg_ach.loc[GENE, sang.columns].values}).to_csv(RES / "sanger_afg3l2.tsv", sep="\t", index=False, float_format="%.6g")
for c in sang.columns:
    recs.append(dict(panel="Sanger", screen=c, line=c, gene=GENE, scaled=sang.at[GENT, c], raw=sg_raw.at[GENE, c]))
print("Sanger lines", sang.shape[1], flush=True)

# ---------------------------------------------------------------- DepMap 24Q4
def read_depmap(name):
    x = pd.read_csv(DM / name, index_col=0)
    ent = x.columns.str.extract(r"\((\d+)\)$")[0]
    if ent.isna().any():
        raise SystemExit(f"{name}: columns without Entrez ids")
    x.columns = ent.astype(int).values
    return x
ge = read_depmap("CRISPRGeneEffect.csv"); gd = read_depmap("CRISPRGeneDependency.csv")
ge = ge.loc[:, ~ge.columns.duplicated()]; gd = gd.loc[:, ~gd.columns.duplicated()]
print("DepMap", ge.shape, gd.shape, flush=True)
model = pd.read_csv(DM / "Model.csv").set_index("ModelID")
negm = ge.loc[:, ge.columns.isin(neg)].median(axis=1); cegm = ge.loc[:, ge.columns.isin(ceg)].median(axis=1)
dep_hart = ge.sub(negm, axis=0).div(cegm - negm, axis=0)
dm = pd.DataFrame({"model": ge.index, "neg_chronos": -ge[GENT].values, "scaled_hart": dep_hart[GENT].values,
                   "dependency_probability": gd[GENT].reindex(ge.index).values,
                   "lineage": model.OncotreeLineage.reindex(ge.index).values})
dm.to_csv(RES / "depmap_afg3l2.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in dm.iterrows():
    recs.append(dict(panel="DepMap", screen=r.model, line=r.model, gene=GENE, scaled=r.scaled_hart, raw=-r.neg_chronos))

df = pd.DataFrame(recs)
df.to_csv(RES / "per_screen.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(qc).to_csv(RES / "screen_qc.tsv", sep="\t", index=False)

# per panel: one value per cell line (mean over a line's screens), then the median over lines
summ = []
for (panel, g), sub in df.groupby(["panel", "gene"], sort=False):
    v = sub.groupby("line", sort=False).scaled.mean()
    summ.append(dict(panel=panel, gene=g, n_lines=int(v.notna().sum()), median=v.median(),
                     n_ge_thresh=int((v >= THRESH).sum()), min=v.min(), max=v.max()))
pd.DataFrame(summ).to_csv(RES / "dataset_summary.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- background: human-over-mouse gaps of common essentials
law_ids = [k for k, v in MOUSE.items() if v[1] == "Lawson_mTKO"]
law = pd.DataFrame({k: mouse_scaled[k] for k in law_ids})
law_line = pd.DataFrame({ln: law[[k for k in law_ids if MOUSE[k][0] == ln]].mean(axis=1)
                         for ln in dict.fromkeys(MOUSE[k][0] for k in law_ids)})
law_med = law_line.dropna().median(axis=1)                       # genes scored in all six lines
tko = pd.DataFrame(human_tko)
tko_med = tko.dropna(thresh=math.ceil(0.8 * tko.shape[1])).median(axis=1)   # genes scored in at least 80% of screens
dep_med = dep_hart.median(axis=0)                                # Hart-scaled per line, like the mouse and TKO values
sang_med = sang.median(axis=1)
HSET = set(m2h.values())
universe = sorted(g for g in dce if g in HSET)

bg, keep = [], {}
for name, hum, mou in [("human TKO vs mouse mTKO", tko_med, law_med),
                       ("DepMap vs mouse mTKO", dep_med, law_med),
                       ("Sanger vs mouse mTKO", sang_med, law_med)]:
    u = [g for g in universe if g in hum.index and g in mou.index and pd.notna(hum[g]) and pd.notna(mou[g])]
    gap = hum[u] - mou[u]
    gg = hum[GENT] - mou[GENT]
    larger = gap[gap > gg].sort_values(ascending=False)
    bg.append(dict(comparison=name, human_median=hum[GENT], mouse_median=mou[GENT], gap=gg, n_universe=len(u),
                   n_larger=len(larger), n_ge=int((gap >= gg).sum()), rank=len(larger) + 1,
                   larger_genes=";".join(h2sym.get(g, str(g)) for g in larger.index)))
    keep[name] = pd.DataFrame({"entrez": u, "symbol": [h2sym.get(g, str(g)) for g in u],
                               "human_median": hum[u].values, "mouse_median": mou[u].values})
pd.DataFrame(bg).to_csv(RES / "background.tsv", sep="\t", index=False, float_format="%.6g")
keep["human TKO vs mouse mTKO"].to_csv(RES / "gene_medians.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(summ).to_string()); print(pd.DataFrame(bg).drop(columns="larger_genes").to_string())
print("done", flush=True)
