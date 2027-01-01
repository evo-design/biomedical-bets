"""Guide-level depletion of every RHOQ guide in DepMap 24Q4 (Avana and KY Cas9 libraries, Humagne-CD Cas12a library),
with the controls used on the page.

Scaling: 0 = median of unique guides (one genome alignment) against DepMap nonessential control genes, 1 = median of
unique guides against common essential control genes.
  global score       per-guide median log fold change over all screens that pass QC, then scaled with the
                     control-guide medians of those per-guide medians
  per-model score    each screen (sequencing column) scaled with its own control-guide medians, then averaged over
                     the replicate columns of a model
Avana columns flagged ExcludeFromCRISPRCombined are left out, as in DepMap's combined gene effect.

Controls written here:
  - guides whose every genome alignment lies in an intergenic region or a nonessential control gene ("inert"
    guides), by number of alignments (how much depletion cutting several harmless sites causes by itself); for the
    Humagne guide pairs, by the number of sites DepMap lists for the pair
  - how often a unique guide against a common essential control gene scores below 0.3 (how often a guide against a
    truly essential gene looks as weak as the clean RHOQ guide)
Writes results/guide_scores.tsv, results/guide_per_model_<lib>.tsv, results/guide_same_models.tsv,
results/inert_guides.tsv (summary), results/inert_guides_Avana.tsv and results/control_guides_Avana.tsv (per guide), and
results/essential_single_guides.tsv.
"""
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "rhoq-retrocopy-guides" / "depmap"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 0  # for quick tests: stop after this many rows

ref_e = set(pd.read_csv(D / "AchillesCommonEssentialControls.csv").iloc[:, 0])
ref_n = set(pd.read_csv(D / "AchillesNonessentialControls.csv").iloc[:, 0])
ssm = pd.read_csv(D / "ScreenSequenceMap.csv")
eff = pd.read_csv(D / "CRISPRInferredGuideEfficacy.csv", index_col=0).Efficacy
LIBNAME = {"Avana": "Avana", "KY": "KY", "Humagne": "Humagne-CD"}

rows, inert_rows, ess_rows = [], [], []
PM = {}
for lib in ("Avana", "KY", "Humagne"):
    gm = pd.read_csv(D / f"{lib}GuideMap.csv")
    gm["Gene"] = gm.Gene.astype(str)
    tgt = gm[gm.Gene.str.startswith("RHOQ (")].drop_duplicates("sgRNA")
    uni = gm[gm.nAlignments == 1]
    e_guides = set(uni[uni.Gene.isin(ref_e)].sgRNA)
    n_guides = set(uni[uni.Gene.isin(ref_n)].sgRNA)
    # inert guides: every alignment row of the guide is intergenic or in a nonessential control gene
    gm["inert"] = gm.Gene.str.startswith("INTERGENIC") | gm.Gene.isin(ref_n)
    agg = gm.groupby("sgRNA").agg(nAl=("nAlignments", "first"), allinert=("inert", "all"))
    inert = agg[agg.allinert]
    keep = set(tgt.sgRNA) | e_guides | n_guides | set(inert.index)
    cols = ssm[(ssm.Library == LIBNAME[lib]) & (ssm.PassesQC.astype(str) == "True")]
    if lib == "Avana":
        cols = cols[cols.ExcludeFromCRISPRCombined.astype(str) == "False"]
    col2model = dict(zip(cols.SequenceID, cols.ModelID))
    data = {}
    with open(D / f"{lib}LogfoldChange.csv") as f:
        header = next(csv.reader([f.readline().rstrip("\n")]))
        idx = [i for i, h in enumerate(header) if h in col2model]
        hdr = [header[i] for i in idx]
        for n, line in enumerate(f):
            if LIMIT and n >= LIMIT:
                break
            k = line[:line.index(",")]
            if k in keep:
                p = line.rstrip("\n").split(",")
                data[k] = np.array([float(p[i]) if p[i] != "" else np.nan for i in idx])
    M = pd.DataFrame(data, index=hdr).T
    print(f"{lib}: {len(hdr)} columns; guides kept {len(M)}; RHOQ guides {len(set(tgt.sgRNA) & set(M.index))}", flush=True)
    E = M.loc[M.index.intersection(list(e_guides))]
    N = M.loc[M.index.intersection(list(n_guides))]
    gmed = M.median(axis=1)
    gE, gN = gmed.reindex(E.index).median(), gmed.reindex(N.index).median()
    glob = (gmed - gN) / (gE - gN)
    cE, cN = E.median(axis=0), N.median(axis=0)
    T = M.loc[M.index.intersection(list(tgt.sgRNA))]
    S = (T - cN) / (cE - cN)
    Sm = S.T.groupby(S.columns.map(col2model)).mean().T  # guides x models
    Sm = Sm[sorted(Sm.columns)]
    Sm.to_csv(RES / f"guide_per_model_{lib}.tsv", sep="\t", float_format="%.6f")
    PM[lib] = Sm
    for _, r in tgt.iterrows():
        g = r.sgRNA
        rows.append(dict(library=lib, guide=g, guide2=r.get("sgRNA2", ""), n_alignments=int(r.nAlignments),
                         used_by_chronos=bool(r.UsedByChronos), drop_reason=r.DropReason if isinstance(r.DropReason, str) else "",
                         chronos_efficacy=eff.get(g, np.nan), global_scaled=glob.get(g, np.nan),
                         model_median_scaled=Sm.loc[g].median() if g in Sm.index else np.nan,
                         n_models=int(Sm.loc[g].notna().sum()) if g in Sm.index else 0,
                         ref_e_median_lfc=gE, ref_n_median_lfc=gN))
    if lib in ("Avana", "KY", "Humagne"):
        for k in (1, 2, 3, 4, 5):
            sel = inert.index[(inert.nAl == k) if k < 5 else (inert.nAl >= 5)]
            v = glob.reindex(sel).dropna()
            inert_rows.append(dict(library=lib, alignments=f"{k}" if k < 5 else "5+", n=len(v), median=v.median(),
                                   q25=v.quantile(0.25), q75=v.quantile(0.75)))
    ev = glob.reindex(list(e_guides)).dropna()
    nv = glob.reindex(list(n_guides)).dropna()
    if lib == "Avana":
        ctl = pd.concat([pd.DataFrame({"guide": ev.index, "set": "essential", "global_scaled": ev.values}),
                         pd.DataFrame({"guide": nv.index, "set": "nonessential", "global_scaled": nv.values})])
        ctl.sort_values(["set", "guide"]).to_csv(RES / "control_guides_Avana.tsv", sep="\t", index=False, float_format="%.6f")
        ine = pd.DataFrame({"guide": inert.index, "n_alignments": inert.nAl.values})
        ine["global_scaled"] = glob.reindex(ine.guide).values
        ine.dropna().sort_values("guide").to_csv(RES / "inert_guides_Avana.tsv", sep="\t", index=False, float_format="%.6f")
    ess_rows.append(dict(library=lib, n_guides=len(ev), frac_below_0_3=(ev < 0.3).mean(), frac_below_0_45=(ev < 0.45).mean()))

R = pd.DataFrame(rows)
R.to_csv(RES / "guide_scores.tsv", sep="\t", index=False, float_format="%.6f")
print(R[["library", "guide", "n_alignments", "used_by_chronos", "chronos_efficacy", "global_scaled",
         "model_median_scaled", "n_models"]].round(3).to_string(index=False), flush=True)
pd.DataFrame(inert_rows).to_csv(RES / "inert_guides.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(ess_rows).to_csv(RES / "essential_single_guides.tsv", sep="\t", index=False, float_format="%.6f")
print(pd.DataFrame(inert_rows).round(3).to_string(index=False))
print(pd.DataFrame(ess_rows).round(3).to_string(index=False))

# models screened with both Avana and KY
A, K = PM["Avana"], PM["KY"]
both = sorted(A.columns.intersection(K.columns))
same = []
for lib, T in (("Avana", A), ("KY", K)):
    for g in T.index:
        v = T.loc[g, both].dropna()
        same.append(dict(library=lib, guide=g, n_models=len(v), median_scaled=v.median()))
pd.DataFrame(same).to_csv(RES / "guide_same_models.tsv", sep="\t", index=False, float_format="%.6f")
print(f"models with Avana and KY: {len(both)}")
print(pd.DataFrame(same).round(3).to_string(index=False))
