"""Cell-type and donor-level comparisons of FMO3 (and FMO1) RNA in human islets, whole pancreas and mouse islets.

    python3 analysis/fmo3-islet-stroma/04_stats.py

Reads the per-cell tables in DATA/fmo3-islet-stroma/work/ and writes small tables to results/:
  celltypes.tsv     per dataset and cell type: cells, FMO3/FMO1/FMO5 counts, positive cells, pooled CPM, mean CPM, share
  donor_pairs.tsv   per dataset and donor: pooled FMO3 and FMO1 CPM in stellate and beta cells (>= 20 cells of each)
  sign_tests.tsv    per dataset: donors with stellate above beta, below, tied, and the two-sided sign test
  replication.tsv   four smaller islet datasets: stellate and beta FMO3, mean per-cell CPM, and a one-sided Fisher
                    exact test of the share of cells with any FMO3 count (stellate above beta)
  tosti.tsv         whole-pancreas nuclei: pooled and per-donor comparisons, depth-matched and denominator checks
  sorted.tsv        sorted alpha and beta cells: FMO3 TPM by sample group
  lcm.tsv           laser-captured islets: insulin-negative minus insulin-positive islets within donors
Pooled CPM = summed counts of the gene / summed counts of all genes x 10^6 over the cells of a group.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
W = DATA / "fmo3-islet-stroma" / "work"
CT = {"type B pancreatic cell": "beta", "pancreatic stellate cell": "stellate", "pancreatic A cell": "alpha",
      "pancreatic D cell": "delta", "pancreatic ductal cell": "ductal", "pancreatic acinar cell": "acinar",
      "pancreatic PP cell": "gamma", "PP cell": "gamma", "endothelial cell": "endothelial",
      "pancreatic epsilon cell": "epsilon", "mast cell": "immune", "leukocyte": "immune", "Schwann cell": "Schwann",
      "unknown": "unknown"}


def load(name):
    c = pd.read_csv(W / f"cells_{name}.tsv.gz", sep="\t")
    c["cell_type"] = c["cell_type"].replace(CT)
    return c


def sign(w, l):
    return binomtest(w, w + l, 0.5).pvalue if w + l else np.nan


sets = {k: load(k) for k in ["islet48", "hpap", "segerstolpe", "muraro", "enge", "lawlor"]}
mouse = load("tms")
mouse = mouse.rename(columns={"Fmo3": "FMO3", "Fmo1": "FMO1", "Fmo5": "FMO5", "Glp1r": "GLP1R"})

# ---- cell-type table ----
rows = []
for name, c in list(sets.items()) + [("tms_mouse", mouse)]:
    tot_fmo3 = c["FMO3"].sum()
    for ct, s in c.groupby("cell_type"):
        r = dict(dataset=name, cell_type=ct, cells=len(s), donors=s["donor"].nunique(), total=s["total"].sum())
        for g in ["FMO3", "FMO1", "FMO5", "GLP1R"]:
            if g not in s:
                continue
            r[f"{g}_counts"] = s[g].sum()
            r[f"{g}_pos"] = int((s[g] > 0).sum())
            r[f"{g}_cpm"] = s[g].sum() / s["total"].sum() * 1e6
            r[f"{g}_meancpm"] = (s[g] / s["total"] * 1e6).mean()
        r["FMO3_share"] = s["FMO3"].sum() / tot_fmo3 if tot_fmo3 > 0 else np.nan
        rows.append(r)
cell = pd.DataFrame(rows).sort_values(["dataset", "cell_type"])
cell.to_csv(R / "celltypes.tsv", sep="\t", index=False, float_format="%.6g")

# ---- donor pairs, stellate vs beta (and delta vs beta) ----
pairs, tests = [], []
for name in ["islet48", "hpap"]:
    c = sets[name]
    for first, min_n in [("stellate", 20), ("stellate", 100), ("delta", 20)]:
        w = l = t = 0
        wf = lf = tf = 0
        for dn, s in c.groupby("donor"):
            a, b = s[s.cell_type == first], s[s.cell_type == "beta"]
            if len(a) < min_n or len(b) < min_n:
                continue
            x, y = a["FMO3"].sum() / a["total"].sum() * 1e6, b["FMO3"].sum() / b["total"].sum() * 1e6
            x1, y1 = a["FMO1"].sum() / a["total"].sum() * 1e6, b["FMO1"].sum() / b["total"].sum() * 1e6
            w, l, t = w + (x > y), l + (x < y), t + (x == y)
            wf, lf, tf = wf + (x1 > y1), lf + (x1 < y1), tf + (x1 == y1)
            if first == "stellate" and min_n == 20:
                pairs.append(dict(dataset=name, donor=dn, disease=s["disease"].iloc[0], n_stellate=len(a), n_beta=len(b),
                                  stellate_FMO3_cpm=x, beta_FMO3_cpm=y, stellate_FMO1_cpm=x1, beta_FMO1_cpm=y1))
        tests.append(dict(dataset=name, gene="FMO3", first=first, min_cells=min_n, wins=int(w), losses=int(l), ties=int(t),
                          p_sign=sign(int(w), int(l))))
        tests.append(dict(dataset=name, gene="FMO1", first=first, min_cells=min_n, wins=int(wf), losses=int(lf), ties=int(tf),
                          p_sign=sign(int(wf), int(lf))))
pd.DataFrame(pairs).to_csv(R / "donor_pairs.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(tests).to_csv(R / "sign_tests.tsv", sep="\t", index=False, float_format="%.6g")

# ---- four smaller datasets (all cells with author labels) ----
rep = []
for name in ["segerstolpe", "muraro", "enge", "lawlor"]:
    c = sets[name].copy()
    for g in ["FMO3", "FMO1"]:
        c[g + "_cpm"] = c[g] / c["total"] * 1e6
    st, be = c[c.cell_type == "stellate"], c[c.cell_type == "beta"]
    rep.append(dict(dataset=name, cells=len(c), donors=c["donor"].nunique(), n_stellate=len(st), n_beta=len(be),
                    stellate_FMO3_counts=st["FMO3"].sum(), stellate_FMO3_pos=int((st["FMO3"] > 0).sum()),
                    beta_FMO3_counts=be["FMO3"].sum(), beta_FMO3_pos=int((be["FMO3"] > 0).sum()),
                    stellate_FMO3_meancpm=st["FMO3_cpm"].mean(), beta_FMO3_meancpm=be["FMO3_cpm"].mean(),
                    beta_over_stellate=be["FMO3_cpm"].mean() / st["FMO3_cpm"].mean(),
                    beta_frac_detected=(be["FMO3"] > 0).mean(), stellate_frac_detected=(st["FMO3"] > 0).mean(),
                    # one-sided Fisher exact test on detection; where beta cells carry no count it equals the exact
                    # permutation P of a Mann-Whitney test (the normal approximation is far too small with this many ties)
                    fisher_p_greater=fisher_exact([[int((st["FMO3"] > 0).sum()), int((st["FMO3"] == 0).sum())],
                                                   [int((be["FMO3"] > 0).sum()), int((be["FMO3"] == 0).sum())]],
                                                  alternative="greater")[1],
                    stellate_FMO1_meancpm=st["FMO1_cpm"].mean(), beta_FMO1_meancpm=be["FMO1_cpm"].mean(),
                    beta_GLP1R_counts=be["GLP1R"].sum(),
                    nonint_frac_FMO3=float(((c["FMO3"] % 1) != 0).sum() / max(1, (c["FMO3"] > 0).sum()))))
pd.DataFrame(rep).to_csv(R / "replication.tsv", sep="\t", index=False, float_format="%.6g")

# ---- Tosti whole-pancreas nuclei ----
X = pd.read_csv(W / "nuclei_tosti.tsv.gz", sep="\t")
S, B = "Activated Stellate", "Beta"
g = X.groupby("cluster")
tc = pd.DataFrame({"nuclei": g.size(), "UMI": g["UMI"].sum(), "FMO3": g["FMO3"].sum(),
                   "FMO3_pos": g["FMO3"].apply(lambda s: int((s > 0).sum())), "FMO1": g["FMO1"].sum()})
tc["FMO3_cpm"] = tc["FMO3"] / tc["UMI"] * 1e6
tc["FMO1_cpm"] = tc["FMO1"] / tc["UMI"] * 1e6
tc["FMO3_share"] = tc["FMO3"] / tc["FMO3"].sum()
tc.to_csv(R / "tosti_clusters.tsv", sep="\t", float_format="%.6g")
tos = []
for dn, s in X.groupby("donor"):
    a, b = s[s.cluster == S], s[s.cluster == B]
    # depth matching within donor: half-octave bins of log2 UMI, weighted by the smaller cell count in each bin
    a2, b2 = a.assign(bin=np.floor(np.log2(a["UMI"]) * 2)), b.assign(bin=np.floor(np.log2(b["UMI"]) * 2))
    ms = mb = 0.0
    for bn in sorted(set(a2["bin"]) & set(b2["bin"])):
        aa, bb = a2[a2["bin"] == bn], b2[b2["bin"] == bn]
        wgt = min(len(aa), len(bb))
        ms += wgt * aa["FMO3"].sum() / aa["UMI"].sum() * 1e6
        mb += wgt * bb["FMO3"].sum() / bb["UMI"].sum() * 1e6
    tos.append(dict(donor=dn, age=s["age"].iloc[0], n_stellate=len(a), n_beta=len(b),
                    stellate_FMO3=a["FMO3"].sum(), beta_FMO3=b["FMO3"].sum(),
                    stellate_cpm=a["FMO3"].sum() / a["UMI"].sum() * 1e6, beta_cpm=b["FMO3"].sum() / b["UMI"].sum() * 1e6,
                    stellate_det=(a["FMO3"] > 0).mean(), beta_det=(b["FMO3"] > 0).mean(),
                    depth_matched_stellate=ms, depth_matched_beta=mb))
tos = pd.DataFrame(tos)
tos.to_csv(R / "tosti_donors.tsv", sep="\t", index=False, float_format="%.6g")
X["UMI_noendo"] = X["UMI"] - X["INS"] - X["IAPP"] - X["GCG"]
tsum = dict(
    stellate_FMO3=tc.loc[S, "FMO3"], stellate_UMI=tc.loc[S, "UMI"], stellate_nuclei=tc.loc[S, "nuclei"],
    stellate_pos=tc.loc[S, "FMO3_pos"], beta_FMO3=tc.loc[B, "FMO3"], beta_UMI=tc.loc[B, "UMI"],
    beta_nuclei=tc.loc[B, "nuclei"], beta_pos=tc.loc[B, "FMO3_pos"], stellate_cpm=tc.loc[S, "FMO3_cpm"],
    beta_cpm=tc.loc[B, "FMO3_cpm"], fold=tc.loc[S, "FMO3_cpm"] / tc.loc[B, "FMO3_cpm"],
    stellate_share=tc.loc[S, "FMO3_share"], beta_share=tc.loc[B, "FMO3_share"],
    stellate_FMO1_cpm=tc.loc[S, "FMO1_cpm"], beta_FMO1_cpm=tc.loc[B, "FMO1_cpm"],
    donors=len(tos), donors_stellate_gt_beta=int((tos.stellate_cpm > tos.beta_cpm).sum()),
    donors_lt=int((tos.stellate_cpm < tos.beta_cpm).sum()),
    sign_p=sign(int((tos.stellate_cpm > tos.beta_cpm).sum()), int((tos.stellate_cpm < tos.beta_cpm).sum())),
    donors_depth_matched_gt=int((tos.depth_matched_stellate > tos.depth_matched_beta).sum()),
    donors_detection_gt=int((tos.stellate_det > tos.beta_det).sum()),
    stellate_cpm_min=tos.stellate_cpm.min(), stellate_cpm_max=tos.stellate_cpm.max(),
    stellate_cpm_noendo=X.loc[X.cluster == S, "FMO3"].sum() / X.loc[X.cluster == S, "UMI_noendo"].sum() * 1e6,
    beta_cpm_noendo=X.loc[X.cluster == B, "FMO3"].sum() / X.loc[X.cluster == B, "UMI_noendo"].sum() * 1e6,
    quiescent_FMO3=tc.loc["Quiescent Stellate", "FMO3"], quiescent_nuclei=tc.loc["Quiescent Stellate", "nuclei"],
    delta_FMO3=tc.loc["Delta", "FMO3"], delta_nuclei=tc.loc["Delta", "nuclei"],
    total_nuclei=len(X), total_FMO3=tc["FMO3"].sum())
pd.Series(tsum).to_csv(R / "tosti.tsv", sep="\t", header=["value"], float_format="%.10g")

# ---- sorted alpha and beta cells (GSE67543) ----
so = pd.read_csv(W / "sorted_gse67543.tsv", sep="\t")
so["group"] = so["sample"].astype(str)
so.to_csv(R / "sorted.tsv", sep="\t", index=False, float_format="%.6g")

# ---- laser-captured islets (GSE284772): insulin-negative minus insulin-positive islets within donors ----
E = pd.read_csv(W / "lcm_gse284772.tsv", sep="\t")
E["ins"] = np.where(E["histology"].str.startswith("INS+"), "pos", "neg")
E["beta"] = E[["INS", "IAPP", "G6PC2", "SLC30A8", "MAFA"]].mean(axis=1)
E["stroma"] = E[["PDGFRB", "COL1A1", "COL1A2", "DCN", "RGS5"]].mean(axis=1)
both = E.groupby("donor")["ins"].nunique()
both = sorted(both[both == 2].index)
diffs = []
for dn in both:
    m = E[E.donor == dn].groupby("ins")[["FMO3", "beta", "stroma", "INS", "GCG", "SST"]].mean()
    d = (m.loc["neg"] - m.loc["pos"]).to_dict()
    d.update(donor=dn, n_pos=int((E[E.donor == dn].ins == "pos").sum()), n_neg=int((E[E.donor == dn].ins == "neg").sum()))
    diffs.append(d)
D = pd.DataFrame(diffs)
D.to_csv(R / "lcm_donors.tsv", sep="\t", index=False, float_format="%.6g")
rho = spearmanr(E["FMO3"], E["beta"])
lsum = dict(islets=len(E), donors=E["donor"].nunique(), donors_both=len(D), islets_pos=int((E.ins == "pos").sum()),
            islets_neg=int((E.ins == "neg").sum()), fmo3_diff=D["FMO3"].mean(), beta_diff=D["beta"].mean(),
            stroma_diff=D["stroma"].mean(), ratio=D["FMO3"].mean() / D["beta"].mean(),
            fmo3_percentile=E["FMO3_percentile_of_all_probes"].iloc[0], rho_fmo3_beta=rho.correlation, rho_p=rho.pvalue)
pd.Series(lsum).to_csv(R / "lcm.tsv", sep="\t", header=["value"], float_format="%.6g")

print(cell[cell.dataset.isin(["islet48", "hpap", "tms_mouse"])][["dataset", "cell_type", "cells", "FMO3_counts", "FMO3_pos",
                                                                 "FMO3_cpm", "FMO1_cpm", "FMO3_share"]].round(4).to_string())
print(pd.DataFrame(tests).to_string())
print(pd.DataFrame(rep).T.to_string())
print(pd.Series(tsum).to_string())
print(so.to_string())
print(pd.Series(lsum).to_string())
