"""Step 01: NR2C2AP and the Elongator / tRNA wobble-uridine (U34) modification pathway in CRISPR fitness screens
(DepMap 24Q4, an Avana-only subset of it, and Sanger Project Score), CCLE proteomics, HAP1 genetic interactions, and
BioPlex 3.0 protein interactions. Writes results/*.tsv and results/numbers_01.json.

Co-essentiality follows one recipe throughout: impute each gene's missing values with its mean, center, remove the
top five principal components of the cell-line x gene matrix (shared growth and screen-quality factors), put the
missing values back, and correlate genes across cell lines (Pearson, pairwise complete).
"""
import itertools
import json
import sys
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
SLUG = HERE.name
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
DL = DATA / SLUG / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

TARGET = "NR2C2AP"
N_PCS = 5
MIN_N = 100              # minimum cell lines with a value for a gene to be kept (CRISPR screens)
MIN_N_PROT = 80          # the same for proteomics
N_DRAW = 10000           # random gene sets for the background of the core-set score
SEED = 34                # U34

ELONGATOR = ["ELP1", "ELP2", "ELP3", "ELP4", "ELP5", "ELP6"]
ACCESSORY = ["KTI12", "DPH3"]                     # Elongator-associated factors (KTI12; DPH3, also called KTI11)
METHYL = ["ALKBH8", "TRMT112"]                    # cm5U -> mcm5U methylation
THIOL = ["CTU1", "CTU2", "URM1", "MOCS3"]         # mcm5U -> mcm5s2U thiolation (URM1 sulfur relay)
PATHWAY = ELONGATOR + ACCESSORY + METHYL + THIOL  # 14 genes of the mcm5s2U34 pathway
CORE9 = ELONGATOR + ["KTI12", "CTU2", "URM1"]     # core set for the genome-wide score (as used for the headline)
HAP1_SET = ELONGATOR + ["KTI12", "CTU1", "CTU2", "URM1", "MOCS3", "DPH3", "ALKBH8"]   # 13 genes, 78 pairs
GROUPS = {   # gene groups for the specificity panel
    "Elongator": ELONGATOR + ["KTI12"],
    "Thiolation": THIOL,
    "Methylation": METHYL,
    "DPH3": ["DPH3"],
    "Diphthamide only": ["DPH1", "DPH2", "DPH5", "DPH6", "DPH7"],
    "Cytosolic Fe-S assembly": ["CIAO1", "CIAO2B", "CIAO3", "MMS19", "NUBP1", "NUBP2", "CIAPIN1", "GLRX3", "BOLA2"],
    "Other tRNA modification": ["TRMT61A", "TRMT6", "METTL1", "WDR4", "NSUN2", "PUS1", "PUS7", "TRMT1", "QTRT1",
                                "ADAT2", "ADAT3"],
    "Namesake": ["NR2C2", "NR2C1"],
}
# old symbols used by Project Score (2019) and some resources
ALIAS = {"IKBKAP": "ELP1", "FAM96B": "CIAO2B", "NARFL": "CIAO3", "FAM96A": "CIAO2A"}
N = {}


# ------------------------------------------------------------------------------------------------ helpers
def remove_pcs(X, k):
    """X: samples x genes with NaN. Mean-impute, center, remove the top-k principal components, restore NaN."""
    nan = np.isnan(X)
    mu = np.nanmean(X, axis=0)
    Xi = np.where(nan, mu[None, :], X)
    Xc = Xi - Xi.mean(axis=0, keepdims=True)
    if k > 0:
        U, s, Vt = np.linalg.svd(Xc, full_matrices=False)
        Xc = Xc - (U[:, :k] * s[:k]) @ Vt[:k, :]
    Xc[nan] = np.nan
    return Xc


def corr_all(df, g):
    """Pearson r (pairwise complete) of column g with every other column, with n and two-sided p."""
    s = df[g]
    r = df.corrwith(s)
    n = df.notna().mul(s.notna(), axis=0).sum(axis=0)
    t = r * np.sqrt((n - 2) / (1 - r.clip(-0.999999, 0.999999) ** 2))
    p = pd.Series(2 * stats.t.sf(np.abs(t), n - 2), index=r.index)
    return pd.DataFrame({"r": r, "n": n, "p": p}).drop(index=g)


def zcols(df):
    """Columns standardised after mean imputation (so that Z.T @ Z / n approximates Pearson r)."""
    X = df.to_numpy(dtype=np.float64)
    X = np.where(np.isnan(X), np.nanmean(X, axis=0)[None, :], X)
    X = X - X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = np.nan
    return X / sd


def screen_analysis(df, label, top_rows, named_rows, keep_all=False):
    """Partners of TARGET, genome-wide core-set score, random-set background, and reciprocal ranks."""
    df = df.loc[:, df.notna().sum() >= MIN_N]
    c = corr_all(df, TARGET)
    c = c[c.n >= MIN_N].sort_values("r", ascending=False)
    c["rank"] = np.arange(1, len(c) + 1)
    for i, (g, row) in enumerate(c.head(30).iterrows()):
        top_rows.append((label, i + 1, g, row.r, row.p, int(row.n), g in PATHWAY))
    for grp, mem in GROUPS.items():
        for g in mem:
            if g in c.index:
                named_rows.append((label, grp, g, c.at[g, "r"], c.at[g, "p"], int(c.at[g, "n"]), int(c.at[g, "rank"])))
    core = [g for g in CORE9 if g in df.columns]
    Z = zcols(df)
    cols = list(df.columns)
    R = (Z.T @ Z[:, [cols.index(g) for g in core]]) / Z.shape[0]            # genes x core
    meanr = pd.Series(np.nanmean(R, axis=1), index=cols).drop(index=core)
    rank = int((meanr > meanr[TARGET]).sum()) + 1
    recip = {}
    for j, g in enumerate(core):
        col = pd.Series(R[:, j], index=cols).drop(index=g)
        recip[g] = int((col > col[TARGET]).sum()) + 1
    t = cols.index(TARGET)
    allr = pd.Series((Z.T @ Z[:, t]) / Z.shape[0], index=cols).drop(index=TARGET)
    obs = float(allr.reindex(core).mean())
    pool = allr.drop(index=core).to_numpy()
    rng = np.random.default_rng(SEED)
    rand = np.array([np.nanmean(rng.choice(pool, len(core), replace=False)) for _ in range(N_DRAW)])
    top10 = list(c.index[:10])
    out = {
        "n_lines": int(df.shape[0]), "n_genes": int(df.shape[1]),
        "top10": top10, "top10_in_pathway": int(sum(g in PATHWAY for g in top10)),
        "top20_in_pathway": int(sum(g in PATHWAY for g in c.index[:20])),
        "r": {g: float(c.at[g, "r"]) for g in set(PATHWAY + sum(GROUPS.values(), [])) if g in c.index},
        "p": {g: float(c.at[g, "p"]) for g in PATHWAY if g in c.index},
        "n": {g: int(c.at[g, "n"]) for g in PATHWAY if g in c.index},
        "core9_used": core, "core9_meanr_target": float(meanr[TARGET]), "core9_rank": rank,
        "core9_n_background": int(len(meanr)),
        "core9_next": [[g, float(v)] for g, v in meanr.sort_values(ascending=False).head(6).items()],
        "core9_target_meanr_direct": obs,
        "random9_p99": float(np.percentile(rand, 99)), "random9_max": float(rand.max()),
        "random9_n_ge": int(np.sum(rand >= obs)),
        "reciprocal_rank": recip,
    }
    print(label, json.dumps({k: out[k] for k in ["n_lines", "n_genes", "top10", "top10_in_pathway", "core9_rank",
                                                  "core9_meanr_target", "random9_p99", "reciprocal_rank"]}), flush=True)
    if keep_all:
        return out, c, meanr
    return out, c, None


def pairs_median(M, genes, min_n):
    """Median Pearson r over all pairs of genes (columns of M, pairwise complete); also the list of pair values."""
    gs = [g for g in genes if g in M.columns]
    vals = []
    for a, b in itertools.combinations(gs, 2):
        x, y = M[a], M[b]
        ok = x.notna() & y.notna()
        if ok.sum() >= min_n:
            vals.append((a, b, float(np.corrcoef(x[ok], y[ok])[0, 1]), int(ok.sum())))
    return vals


top_rows, named_rows = [], []

# ------------------------------------------------------------------------------------------------ DepMap 24Q4
ge = pd.read_csv(DL / "depmap_24q4" / "CRISPRGeneEffect.csv", index_col=0)
ge.columns = [c.split(" (")[0] for c in ge.columns]
if ge.columns.duplicated().any():
    raise ValueError(f"duplicate DepMap symbols: {list(ge.columns[ge.columns.duplicated()])[:5]}")
ge = ge.sort_index().astype(np.float64)
N["depmap_shape"] = list(ge.shape)

# fitness variance of the namesake partner and of the target (is NR2C2 essential enough to test?)
ess = {}
for g in ["NR2C2", TARGET, "ELP2", "ELP3", "KTI12"]:
    x = ge[g].dropna()
    ess[g] = {"n": int(len(x)), "mean": float(x.mean()), "sd": float(x.std()), "frac_lt_m05": float((x < -0.5).mean())}
N["essentiality"] = ess

dep_raw, c_raw, _ = screen_analysis(ge, "DepMap raw", top_rows, named_rows)
dep_pc = pd.DataFrame(remove_pcs(ge.to_numpy(), N_PCS), index=ge.index, columns=ge.columns)
dep_pc5, c_dep, meanr_dep = screen_analysis(dep_pc, "DepMap PC5", top_rows, named_rows, keep_all=True)
N["depmap_raw"], N["depmap_pc5"] = dep_raw, dep_pc5
c_dep[["r", "p", "n", "rank"]].rename_axis("gene").reset_index().to_csv(
    RES / "depmap_pc5_partners.tsv", sep="\t", index=False, float_format="%.6g")
meanr_dep.rename("meanr_core9").rename_axis("gene").reset_index().sort_values("gene").to_csv(
    RES / "depmap_pc5_core9_score.tsv", sep="\t", index=False, float_format="%.6f")

# pathway pairs in DepMap (positive control for the HAP1 comparison)
dep_pairs = pairs_median(dep_pc, HAP1_SET, MIN_N)

# ------------------------------------------------------------------------------------------------ Avana-only
# DepMap 24Q4 merges Avana-library screens with KY-library screens from the Sanger institute; dropping every model
# that has a KY screen makes the DepMap result independent of Project Score's screens.
sm = pd.read_csv(DL / "depmap_24q4" / "CRISPRScreenMap.csv")
sm["lib"] = sm["ScreenID"].str.extract(r"\.([A-Z]+)\d*$")[0]
libs = sm.groupby("ModelID")["lib"].apply(set)
keep = sorted(m for m, s in libs.items() if "AV" in s and "KY" not in s)
ge_av = ge.loc[ge.index.intersection(keep)]
N["avana_only_n_with_ky"] = int(sum("KY" in s for s in libs.reindex(ge.index).dropna()))
av_pc = pd.DataFrame(remove_pcs(ge_av.to_numpy(), N_PCS), index=ge_av.index, columns=ge_av.columns)
N["avana_only_pc5"], _, _ = screen_analysis(av_pc, "DepMap Avana-only PC5", top_rows, named_rows)
del ge_av, av_pc

# ------------------------------------------------------------------------------------------------ Project Score
with zipfile.ZipFile(DL / "sanger" / "essentiality_matrices.zip") as z:
    with z.open("EssentialityMatrices/01_corrected_logFCs.tsv") as f:
        ps = pd.read_csv(f, sep="\t", index_col=0)
ps.index = [ALIAS.get(g, g) for g in ps.index]
if ps.index.duplicated().any():
    raise ValueError("duplicate Project Score symbols after alias mapping")
ps = ps.T.sort_index().astype(np.float64)
N["projectscore_shape"] = list(ps.shape)
ps_pc = pd.DataFrame(remove_pcs(ps.to_numpy(), N_PCS), index=ps.index, columns=ps.columns)
N["projectscore_pc5"], c_ps, _ = screen_analysis(ps_pc, "Project Score PC5", top_rows, named_rows)
N["projectscore_raw"], _, _ = screen_analysis(ps, "Project Score raw", top_rows, named_rows)
both = c_dep[["r"]].join(c_ps[["r"]], lsuffix="_depmap", rsuffix="_projectscore", how="inner")
both["in_pathway"] = both.index.isin(PATHWAY)
both.rename_axis("gene").reset_index().sort_values("gene").to_csv(
    RES / "depmap_vs_projectscore.tsv", sep="\t", index=False, float_format="%.6f")
N["depmap_vs_projectscore"] = {"n_genes": int(len(both)),
                               "r_all_genes": float(np.corrcoef(both.r_depmap, both.r_projectscore)[0, 1])}
del ps, ps_pc

# ------------------------------------------------------------------------------------------------ CCLE proteomics
nus = pd.read_csv(DL / "ccle_prot" / "protein_quant_current_normalized.csv.gz", low_memory=False).copy()
scols = [c for c in nus.columns if "_TenPx" in c]
nus = nus.assign(nn=nus[scols].notna().sum(axis=1)).dropna(subset=["Gene_Symbol"])
nus = nus.sort_values(["nn", "Protein_Id"], ascending=[False, True]).drop_duplicates("Gene_Symbol")
nmat = nus.set_index("Gene_Symbol")[scols].T
ncell = nmat.groupby([c.split("_TenPx")[0] for c in nmat.index]).mean().sort_index()
ncell = ncell.loc[:, ncell.notna().sum() >= MIN_N_PROT]
npc = pd.DataFrame(remove_pcs(ncell.to_numpy(np.float64), N_PCS), index=ncell.index, columns=ncell.columns)
cp = corr_all(npc, TARGET)
cp = cp[cp.n >= MIN_N_PROT].sort_values("r", ascending=False)
cp["rank"] = np.arange(1, len(cp) + 1)
prot = {"n_lines_target": int(ncell[TARGET].notna().sum()), "n_proteins": int(ncell.shape[1]),
        "top10": list(cp.index[:10]), "top10_in_pathway": int(sum(g in PATHWAY for g in cp.index[:10])),
        "named": {g: {"r": float(cp.at[g, "r"]), "p": float(cp.at[g, "p"]), "n": int(cp.at[g, "n"]),
                      "rank": int(cp.at[g, "rank"])}
                  for g in PATHWAY + ["BOLA2", "NR2C2"] if g in cp.index}}
N["ccle_proteomics_pc5"] = prot
cp.rename_axis("gene").reset_index().to_csv(RES / "ccle_proteomics_pc5_partners.tsv", sep="\t", index=False,
                                            float_format="%.6g")
print("proteomics", json.dumps({k: prot[k] for k in ["n_lines_target", "top10"]}),
      {g: round(v["r"], 3) for g, v in prot["named"].items()}, flush=True)

# ------------------------------------------------------------------------------------------------ HAP1 qGI
idx = pd.read_csv(DL / "orcs" / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt", sep="\t", low_memory=False)
idx = idx.rename(columns={"#SCREEN_ID": "SCREEN_ID"})
bill = idx[(idx["SOURCE_ID"].astype(str) == "42049019") & idx["SCORE.1_TYPE"].astype(str).str.contains("qGI")].copy()
bill["query"] = bill["CONDITION_NAME"].str.extract(r"Mutation: (\S+) \(")[0]
if len(bill) != 222 or bill["query"].isna().any():
    raise ValueError(f"unexpected Billmann screen list ({len(bill)} screens)")
parts = []
for sid, q in zip(bill["SCREEN_ID"], bill["query"]):
    d = pd.read_csv(DL / "orcs" / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt", sep="\t", low_memory=False,
                    usecols=["IDENTIFIER_ID", "OFFICIAL_SYMBOL", "SCORE.1"], dtype={"IDENTIFIER_ID": str})
    d["SCORE.1"] = pd.to_numeric(d["SCORE.1"].replace("-", np.nan), errors="coerce")
    parts.append(d.assign(screen=sid))
L = pd.concat(parts, ignore_index=True)
Q = L.pivot_table(index="OFFICIAL_SYMBOL", columns="screen", values="SCORE.1", aggfunc="mean").T   # screens x genes
Q.columns = [ALIAS.get(g, g) for g in Q.columns]
Q = Q.loc[:, ~pd.Index(Q.columns).duplicated()]
hap_pairs = pairs_median(Q, HAP1_SET, MIN_N)
hq = corr_all(Q.loc[:, Q.notna().sum() >= MIN_N], TARGET)
hq = hq[hq.n >= MIN_N].sort_values("r", ascending=False)
hq["rank"] = np.arange(1, len(hq) + 1)
N["hap1"] = {"n_screens": int(Q.shape[0]), "n_genes": int(Q.shape[1]),
             "target_measured": bool(TARGET in Q.columns),
             "pathway_pairs_n": len(hap_pairs),
             "pathway_pairs_median_r": float(np.median([v[2] for v in hap_pairs])),
             "target_r": {g: float(hq.at[g, "r"]) for g in HAP1_SET if g in hq.index},
             "target_top10": list(hq.index[:10])}
N["depmap_pc5_pathway_pairs"] = {"n": len(dep_pairs), "median_r": float(np.median([v[2] for v in dep_pairs])),
                                 "min_r": float(np.min([v[2] for v in dep_pairs]))}
pd.DataFrame([("DepMap PC5",) + v for v in dep_pairs] + [("HAP1 qGI",) + v for v in hap_pairs],
             columns=["dataset", "gene_a", "gene_b", "r", "n"]).to_csv(
    RES / "pathway_pairs.tsv", sep="\t", index=False, float_format="%.6f")
print("HAP1", json.dumps(N["hap1"]), json.dumps(N["depmap_pc5_pathway_pairs"]), flush=True)
del L, Q

# ------------------------------------------------------------------------------------------------ BioPlex 3.0
bp = []
for f, lab in [("BioPlex_293T_Network_10K_Dec_2019.tsv", "293T"), ("BioPlex_HCT116_Network_5.5K_Dec_2019.tsv", "HCT116")]:
    d = pd.read_csv(DL / "bioplex" / f, sep="\t")
    bp.append(pd.DataFrame({"a": d["SymbolA"].map(lambda g: ALIAS.get(g, g)),
                            "b": d["SymbolB"].map(lambda g: ALIAS.get(g, g)), "cells": lab}))
bp = pd.concat(bp, ignore_index=True)
bpo = {}
for lab, d in bp.groupby("cells"):
    nodes = set(d["a"]) | set(d["b"])
    e3 = d[(d["a"] == "ELP3") | (d["b"] == "ELP3")]
    elp3_partners = sorted((set(e3["a"]) | set(e3["b"])) - {"ELP3"})
    pw = d[d["a"].isin(PATHWAY) | d["b"].isin(PATHWAY)]
    pw_partners = sorted((set(pw["a"]) | set(pw["b"])))
    bpo[lab] = {"n_proteins": len(nodes), "target_in_network": TARGET in nodes,
                "elp3_partners_in_pathway": [g for g in elp3_partners if g in PATHWAY],
                "elp3_n_partners": len(elp3_partners),
                "pathway_proteins_in_network": sorted(g for g in PATHWAY if g in nodes),
                "target_partner_of_pathway": TARGET in pw_partners}
N["bioplex"] = bpo
print("BioPlex", json.dumps(bpo), flush=True)

# ------------------------------------------------------------------------------------------------ write
pd.DataFrame(top_rows, columns=["dataset", "rank", "gene", "r", "p", "n", "in_pathway"]).to_csv(
    RES / "top_partners.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(named_rows, columns=["dataset", "group", "gene", "r", "p", "n", "rank"]).to_csv(
    RES / "named_partners.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(N, open(RES / "numbers_01.json", "w"), indent=1, sort_keys=True)
print("done", flush=True)
