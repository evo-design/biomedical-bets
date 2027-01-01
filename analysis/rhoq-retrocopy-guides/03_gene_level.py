"""Gene-level RHOQ dependency across methods and species, and the TP53 split of guide-level depletion.

  DepMap 24Q4 CRISPR (Chronos gene effect and dependency probability; common essential list)
  DEMETER2 v6 combined RNAi, scaled 0 = median of nonessential controls, 1 = median of common essential controls
  Sanger Project Score (binary dependency calls; Bayes factors scaled like DEMETER2)
  mouse screens in BioGRID ORCS (mouse_screens.py)
  TP53: models with a damaging or hotspot TP53 mutation against the rest (DepMap 24Q4 mutation matrices), for the
        Avana guides that can cut the copies and the guide that cannot
Writes results/gene_level.tsv (one row per measure), results/mouse_screens.tsv, results/mouse_lines.tsv,
results/mouse_screens_left_out.tsv, results/depmap_rhoq_by_model.tsv, results/demeter2_rhoq.tsv, results/tp53_split.tsv, results/tp53_per_model.tsv,
results/liver_models.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from mouse_screens import score_genes, left_out  # noqa: E402

DL = DATA / "rhoq-retrocopy-guides"
D = DL / "depmap"
RES = HERE / "results"
COL = "RHOQ (23433)"
out = []


def add(measure, value, note=""):
    out.append(dict(measure=measure, value=value, note=note))
    print(f"{measure}: {value} {note}", flush=True)


# ---------------------------------------------------------------- DepMap CRISPR
pick = lambda c: c == "" or c.startswith("Unnamed") or c == COL
eff = pd.read_csv(D / "CRISPRGeneEffect.csv", index_col=0, usecols=pick)[COL].dropna()
dep = pd.read_csv(D / "CRISPRGeneDependency.csv", index_col=0, usecols=pick)[COL].dropna()
model = pd.read_csv(D / "Model.csv", index_col=0)
add("depmap_n_models", len(eff))
add("depmap_median_effect", eff.median())
add("depmap_n_dependent", int((dep >= 0.5).sum()))
add("depmap_n_dep_models", len(dep))
add("depmap_frac_dependent", (dep >= 0.5).mean())
ce = pd.read_csv(D / "CRISPRInferredCommonEssentials.csv").iloc[:, 0]
add("depmap_common_essential", bool(COL in set(ce)))
add("lrr1_common_essential", bool("LRR1 (122769)" in set(ce)), "gene holding the chromosome 14 copy")
liver = model.index[model.OncotreeLineage == "Liver"]
add("depmap_liver_n", len(eff.reindex(liver).dropna()))
add("depmap_liver_frac_dependent", (dep.reindex(liver).dropna() >= 0.5).mean())
pd.DataFrame({"gene_effect": eff, "dependency": dep.reindex(eff.index)}).sort_index().to_csv(
    RES / "depmap_rhoq_by_model.tsv", sep="\t", float_format="%.6f")

# ---------------------------------------------------------------- DEMETER2 RNAi
d2 = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
ref_e = pd.read_csv(D / "AchillesCommonEssentialControls.csv").iloc[:, 0]
ref_n = pd.read_csv(D / "AchillesNonessentialControls.csv").iloc[:, 0]
Ei, Ni = d2.index.intersection(ref_e), d2.index.intersection(ref_n)
mE, mN = d2.loc[Ei].median(axis=1).median(), d2.loc[Ni].median(axis=1).median()
v = d2.loc[COL].dropna()
sc = (v - mN) / (mE - mN)
add("d2_n_lines", len(v))
add("d2_median_raw", v.median())
add("d2_median_scaled", sc.median())
add("d2_frac_below_minus0_5", (v < -0.5).mean())
gene_sc = (d2.median(axis=1) - mN) / (mE - mN)
add("d2_frac_essential_controls_at_or_below_rhoq", (gene_sc[Ei] <= sc.median()).mean(), f"n={len(Ei)}")
add("d2_n_essential_controls", len(Ei))
add("d2_essential_controls_median_scaled", gene_sc[Ei].median())
liv = [c for c in v.index if c.endswith("_LIVER")]
add("d2_liver_n", len(liv))
add("d2_liver_median_scaled", sc[liv].median())
add("d2_liver_n_below_minus0_5", int((v[liv] < -0.5).sum()))
for cl in ("HUH7_LIVER", "HEPG2_LIVER", "SNU449_LIVER"):
    add(f"d2_scaled_{cl}", sc.get(cl, np.nan))
pd.DataFrame({"d2": v, "scaled": sc}).sort_index().to_csv(RES / "demeter2_rhoq.tsv", sep="\t", float_format="%.6f")

# ---------------------------------------------------------------- Sanger Project Score
bn = pd.read_csv(DL / "sanger" / "04_binaryDepScores.tsv", sep="\t", index_col=0)
bf = pd.read_csv(DL / "sanger" / "02a_BayesianFactors.tsv", sep="\t", index_col=0)
syE = set(ref_e.str.split(" ").str[0])
syN = set(ref_n.str.split(" ").str[0])
bE = bf.loc[bf.index.intersection(syE)].median(axis=0)
bN = bf.loc[bf.index.intersection(syN)].median(axis=0)
b = bn.loc["RHOQ"].dropna()
add("sanger_n_lines", len(b))
add("sanger_n_dependent", int(b.sum()))
add("sanger_frac_dependent", b.mean())
add("sanger_median_scaled_bf", ((bf.loc["RHOQ"] - bN) / (bE - bN)).dropna().median())

# ---------------------------------------------------------------- mouse screens
R, L = score_genes(DL / "orcs" / "BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz",
                   DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", D / "AchillesCommonEssentialControls.csv",
                   D / "AchillesNonessentialControls.csv", {"Rhoq": "104215"})
R.to_csv(RES / "mouse_screens.tsv", sep="\t", index=False, float_format="%.6f")
L.to_csv(RES / "mouse_lines.tsv", sep="\t", index=False, float_format="%.6f")
print(L.round(3).to_string(index=False), flush=True)
add("mouse_n_lines", len(L))
add("mouse_rhoq_min", L.Rhoq.min())
add("mouse_rhoq_max", L.Rhoq.max())
add("mouse_rhoq_median", L.Rhoq.median())
add("mouse_n_lines_above95", int(L.Rhoq_above95_any.sum()))
add("mouse_recall_min", L.recall.min())
add("mouse_recall_max", L.recall.max())
# screens checked and left out (mouse_screens.LEFT_OUT): controls on the raw log2 fold change
X = left_out(DL / "orcs" / "BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz",
             DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", D / "AchillesCommonEssentialControls.csv",
             D / "AchillesNonessentialControls.csv", "104215")
X.to_csv(RES / "mouse_screens_left_out.tsv", sep="\t", index=False, float_format="%.6f")
print(X.to_string(index=False), flush=True)

# ---------------------------------------------------------------- TP53 split (Avana guides)
pick53 = lambda c: c == "" or c.startswith("Unnamed") or c.startswith("TP53 (")
dmg = pd.read_csv(D / "OmicsSomaticMutationsMatrixDamaging.csv", index_col=0, usecols=pick53).iloc[:, 0]
hot = pd.read_csv(D / "OmicsSomaticMutationsMatrixHotspot.csv", index_col=0, usecols=pick53).iloc[:, 0]
idx = dmg.index.union(hot.index)
tp53 = (dmg.reindex(idx).fillna(0) > 0) | (hot.reindex(idx).fillna(0) > 0)
G = pd.read_csv(RES / "guide_per_model_Avana.tsv", sep="\t", index_col=0)
S = pd.read_csv(RES / "guide_copy_summary.tsv", sep="\t")
S = S[S.library == "Avana"]
cut = S.guide[S.copies_cut > 0].tolist()
non = S.guide[S.copies_cut == 0].tolist()
cutm, nonm = G.loc[cut].mean(), G.loc[non].mean()
t = tp53.reindex(G.columns)
ok = t.notna()
wt, mu = ok & ~t.fillna(False).astype(bool), ok & t.fillna(False).astype(bool)
pen = cutm - nonm
rows = [dict(group="TP53 wild type", n=int(wt.sum()), cutting=cutm[wt].median(), non_cutting=nonm[wt].median(),
             difference=pen[wt].median()),
        dict(group="TP53 mutant", n=int(mu.sum()), cutting=cutm[mu].median(), non_cutting=nonm[mu].median(),
             difference=pen[mu].median())]
pd.DataFrame({"tp53_mutant": t, "cutting_mean": cutm, "non_cutting": nonm}).dropna().sort_index().to_csv(
    RES / "tp53_per_model.tsv", sep="\t", float_format="%.6f")
pd.DataFrame(rows).to_csv(RES / "tp53_split.tsv", sep="\t", index=False, float_format="%.6f")
print(pd.DataFrame(rows).round(3).to_string(index=False))
add("tp53_mwu_p_difference", mannwhitneyu(pen[wt], pen[mu]).pvalue)
add("tp53_mwu_p_noncutting", mannwhitneyu(nonm[wt], nonm[mu]).pvalue)
# liver lines (Avana guide level)
lv = [m for m in G.columns if m in set(liver)]
pd.DataFrame({"ModelID": sorted(lv)}).to_csv(RES / "liver_models.tsv", sep="\t", index=False)
add("avana_liver_n", len(lv))
for g in cut + non:
    add(f"avana_liver_median_{g}", G.loc[g, lv].median())
pd.DataFrame(out).to_csv(RES / "gene_level.tsv", sep="\t", index=False)
