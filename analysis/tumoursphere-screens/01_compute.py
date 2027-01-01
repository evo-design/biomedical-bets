#!/usr/bin/env python3
"""Step 01: quality checks on the public lung spheroid (Han et al. 2020) and breast tumoursphere (Stiff et al. 2024)
genome-wide CRISPR screens.

Part A  BioGRID-ORCS records: agreement of the 3D-versus-2D gene scores between cell lines (Spearman, all pairs) and
        separation of core-essential from non-essential genes by each screen arm (AUROC; Hart CEGv2/NEGv1 and a
        DepMap-derived set), plus the lung-breast correlation of combined (Stouffer) scores.
Part B  Fidelity of the two Stiff records against the authors' Supplementary Data 1.
Part C  Re-scoring of the Stiff screens from the authors' guide counts on GEO (GSE243882): counts per million, guide
        log2 fold changes, gene medians; essential-gene AUROC, between-line agreement, and split-half reliability
        within each line (library A guides against library B guides); per-sample count checks.

Inputs (fetch_data.sh): ORCS 2.0.19 screens 1238, 1240, 1242-1248, 2569, 2570; GEO count tables and sample records;
Supplementary Data 1; Hart CEGv2/NEGv1; DepMap 24Q4 CRISPRGeneEffect; HGNC complete set.
Outputs (results/): pairs_orcs.tsv, auroc_orcs.tsv, fidelity.tsv, counts_qc.tsv, auroc_counts.tsv, splithalf.tsv,
between_lines.tsv, arm_ranks.tsv, lorenz.tsv, numbers_01.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "tumoursphere-screens" / "dl"
N = {}

LUNG = ["H23", "H2009", "H1975"]
BREAST = ["HCC1395", "MCF7"]
DIFF = {"H23": 1242, "H2009": 1245, "H1975": 1248, "HCC1395": 2569, "MCF7": 2570}
LABEL = {"H23": "NCI-H23", "H2009": "NCI-H2009", "H1975": "NCI-H1975", "HCC1395": "HCC1395", "MCF7": "MCF-7"}
# screen arms: (study, line, condition, ORCS screen, score column)
ARMS = [("Han", "H23", "2D", 1238, "SCORE.1"), ("Han", "H23", "3D", 1240, "SCORE.1"),
        ("Han", "H2009", "2D", 1243, "SCORE.1"),
        ("Han", "H2009", "3D", 1244, "SCORE.1"), ("Han", "H1975", "2D", 1246, "SCORE.1"),
        ("Han", "H1975", "3D", 1247, "SCORE.1"), ("Stiff", "HCC1395", "2D", 2569, "SCORE.4"),
        ("Stiff", "HCC1395", "3D", 2569, "SCORE.2"), ("Stiff", "MCF7", "2D", 2570, "SCORE.4"),
        ("Stiff", "MCF7", "3D", 2570, "SCORE.2")]


def orcs_raw(sid):
    return pd.read_csv(DL / "orcs" / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt", sep="\t", dtype=str)


def orcs_score(sid, col, dup="mean"):
    """Gene score keyed by Entrez ID; duplicate Entrez rows averaged (dup='mean') or the first kept (dup='first')."""
    d = orcs_raw(sid)
    N[f"orcs_{sid}_rows_not_entrez"] = int((d["IDENTIFIER_TYPE"] != "ENTREZ_GENE").sum())
    d = d[d["IDENTIFIER_TYPE"] == "ENTREZ_GENE"]
    s = pd.DataFrame({"e": pd.to_numeric(d["IDENTIFIER_ID"], errors="raise").astype(int),
                      "v": pd.to_numeric(d[col].replace("-", np.nan), errors="coerce")}).dropna()
    if len(s) == 0:
        raise RuntimeError(f"screen {sid} {col}: no numeric values")
    N[f"orcs_{sid}_{col}_dup_rows"] = int(s["e"].duplicated().sum())
    out = s.groupby("e")["v"].mean() if dup == "mean" else s.drop_duplicates("e").set_index("e")["v"]
    return out.sort_index()


def spearman_ci(r, n):
    """95% interval for a Spearman correlation (Fisher z with the Bonett-Wright standard error)."""
    se = np.sqrt((1 + r * r / 2) / (n - 3))
    z = np.arctanh(r)
    return float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


def auroc(score, pos, neg):
    """P(a positive gene scores lower than a negative gene); ties count one half."""
    e = score.reindex(sorted(pos)).dropna()
    n = score.reindex(sorted(neg)).dropna()
    u = stats.mannwhitneyu(-e.values, -n.values, alternative="two-sided")[0]
    return float(u / (len(e) * len(n))), len(e), len(n), e, n


def vdw(x):
    x = x.dropna()
    return pd.Series(stats.norm.ppf(stats.rankdata(x.values) / (len(x) + 1)), index=x.index)


# ------------------------------------------------------------------ reference gene sets
ceg = pd.read_csv(DL / "hart" / "CEGv2.txt", sep="\t")
neg = pd.read_csv(DL / "hart" / "NEGv1.txt", sep="\t")
N["hart_ceg_genes"] = int(len(ceg))
N["hart_neg_genes"] = int(len(neg))
CEG = set(ceg["ENTREZ_ID"].dropna().astype(int))
NEG = set(neg["ENTREZ_ID"].dropna().astype(int))
dep = pd.read_csv(PUBLIC / "data" / "depmap_24q4" / "CRISPRGeneEffect.csv", index_col=0)
dep.columns = [int(re.search(r"\((\d+)\)$", c).group(1)) for c in dep.columns]
N["depmap_lines"] = int(dep.shape[0])
med = dep.median(axis=0)
DEP_ESS = set(med.index[med < -1.0])
DEP_NON = set(med.index[med > -0.05])
N["depmap_ess_genes"] = len(DEP_ESS)
N["depmap_non_genes"] = len(DEP_NON)
DEP_GENES = set(dep.columns)
del dep

# ------------------------------------------------------------------ Part A1: between-line agreement (ORCS)
rows = []
for dup in ("mean", "first"):
    D = pd.DataFrame({k: orcs_score(v, "SCORE.1", dup) for k, v in DIFF.items()})
    names = list(DIFF)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            m = D[[a, b]].dropna()
            rho, p = stats.spearmanr(m[a], m[b])
            lo, hi = spearman_ci(rho, len(m))
            grp = "lung" if {a, b} <= set(LUNG) else ("breast" if {a, b} <= set(BREAST) else "cross")
            rows.append(dict(dup=dup, a=a, b=b, group=grp, n=len(m), spearman=rho, p=p, ci_lo=lo, ci_hi=hi,
                             pearson=stats.pearsonr(m[a], m[b])[0]))
    if dup == "mean":
        # same five screens restricted to genes scored in all five
        m5 = D.dropna()
        N["orcs_genes_in_all5"] = int(len(m5))
        for a, b in [("HCC1395", "MCF7")]:
            N["orcs_breast_spearman_all5"] = float(stats.spearmanr(m5[a], m5[b])[0])
        N["orcs_lung_spearman_all5_min"] = float(min(stats.spearmanr(m5[a], m5[b])[0]
                                                     for a, b in [("H23", "H2009"), ("H23", "H1975"), ("H2009", "H1975")]))
pairs = pd.DataFrame(rows)
pairs.to_csv(RES / "pairs_orcs.tsv", sep="\t", index=False, float_format="%.6g")
pm = pairs[pairs.dup == "mean"]
for grp in ("lung", "breast", "cross"):
    g = pm[pm.group == grp]
    N[f"orcs_{grp}_spearman_min"] = float(g.spearman.min())
    N[f"orcs_{grp}_spearman_max"] = float(g.spearman.max())
    N[f"orcs_{grp}_n_min"] = int(g.n.min())
    N[f"orcs_{grp}_n_max"] = int(g.n.max())
    N[f"orcs_{grp}_p_max"] = float(g.p.max())
br = pm[pm.group == "breast"].iloc[0]
N["orcs_breast_spearman"] = float(br.spearman)
N["orcs_breast_p"] = float(br.p)
N["orcs_breast_n"] = int(br.n)
N["orcs_breast_ci_lo"] = br.ci_lo
N["orcs_breast_ci_hi"] = br.ci_hi
N["orcs_lung_ci_lo_min"] = float(pm[pm.group == "lung"].ci_lo.min())
N["orcs_breast_pearson"] = float(br.pearson)
pf = pairs[pairs.dup == "first"]
N["orcs_first_breast_spearman"] = float(pf[pf.group == "breast"].spearman.iloc[0])
N["orcs_first_lung_spearman_min"] = float(pf[pf.group == "lung"].spearman.min())
N["orcs_first_lung_spearman_max"] = float(pf[pf.group == "lung"].spearman.max())

# lung-breast correlation of combined scores (rank-normal per screen, Stouffer per study; genes in DepMap and in >= 4
# of the 5 screens), the form in which the original lineage claim was made
D = pd.DataFrame({k: orcs_score(v, "SCORE.1") for k, v in DIFF.items()})
D = D[D.index.isin(DEP_GENES)]
Z = pd.DataFrame({k: vdw(D[k]) for k in D}).reindex(D.index)
Z = Z[Z.notna().sum(axis=1) >= 4]
zl = Z[LUNG].sum(axis=1) / np.sqrt(Z[LUNG].notna().sum(axis=1))
zb = Z[BREAST].sum(axis=1) / np.sqrt(Z[BREAST].notna().sum(axis=1).clip(lower=1))
ok = Z[LUNG].notna().any(axis=1) & Z[BREAST].notna().any(axis=1)
r, p = stats.pearsonr(zl[ok], zb[ok])
N["stouffer_lung_breast_pearson"] = float(r)
N["stouffer_lung_breast_p"] = float(p)
N["stouffer_lung_breast_n"] = int(ok.sum())

# ------------------------------------------------------------------ Part A2: essential-gene AUROC per arm (ORCS)
rows, ranks = [], []
for study, line, cond, sid, col in ARMS:
    s = orcs_score(sid, col)
    pct = s.rank(pct=True)
    for setname, pos, ng in (("hart", CEG, NEG), ("depmap", DEP_ESS, DEP_NON)):
        a, ne, nn, e, n = auroc(s, pos, ng)
        rows.append(dict(study=study, line=line, condition=cond, screen=sid, column=col, set=setname, auroc=a,
                         n_ess=ne, n_non=nn, median_ess=float(e.median()), median_non=float(n.median())))
        if setname == "hart":
            for gset, idx in (("essential", e.index), ("nonessential", n.index)):
                ranks.append(pd.DataFrame({"study": study, "line": line, "condition": cond, "set": gset,
                                           "entrez": idx, "pct": pct.reindex(idx).values}))
auc = pd.DataFrame(rows)
auc.to_csv(RES / "auroc_orcs.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(ranks).sort_values(["study", "line", "condition", "set", "entrez"]).to_csv(
    RES / "arm_ranks.tsv", sep="\t", index=False, float_format="%.6g")
for st in ("Han", "Stiff"):
    for setname in ("hart", "depmap"):
        g = auc[(auc.study == st) & (auc.set == setname)]
        N[f"auroc_{st}_{setname}_min"] = float(g.auroc.min())
        N[f"auroc_{st}_{setname}_max"] = float(g.auroc.max())
        N[f"auroc_{st}_{setname}_ness_min"] = int(g.n_ess.min())
        N[f"auroc_{st}_{setname}_ness_max"] = int(g.n_ess.max())
        N[f"auroc_{st}_{setname}_nnon_min"] = int(g.n_non.min())
        N[f"auroc_{st}_{setname}_nnon_max"] = int(g.n_non.max())
for _, rr in auc.iterrows():
    N[f"auroc_{rr.set}_{rr.line}_{rr.condition}"] = float(rr.auroc)
    if rr.set == "hart":
        N[f"median_ess_{rr.line}_{rr.condition}"] = float(rr.median_ess)
        N[f"median_non_{rr.line}_{rr.condition}"] = float(rr.median_non)
N["auroc_gap_hart"] = N["auroc_Han_hart_min"] - N["auroc_Stiff_hart_max"]

# ------------------------------------------------------------------ Part B: ORCS records against Supplementary Data 1
xl = DL / "stiff2024" / "42003_2024_6555_MOESM4_ESM.xlsx"
rows, fid_genes = [], []
for line, sid in (("MCF7", 2570), ("HCC1395", 2569)):
    sup = pd.read_excel(xl, sheet_name=f"{line}_PCGs").drop_duplicates("Gene").set_index("Gene")
    N[f"supp_{line}_genes"] = int(len(sup))
    o = orcs_raw(sid).drop_duplicates("OFFICIAL_SYMBOL").set_index("OFFICIAL_SYMBOL")
    common = sup.index.intersection(o.index)
    for ocol, scol in (("SCORE.1", f"{line}_3D-2D"), ("SCORE.2", f"{line}_3D_beta"), ("SCORE.4", f"{line}_2D_beta")):
        a = pd.to_numeric(o.loc[common, ocol], errors="coerce")
        b = pd.to_numeric(sup.loc[common, scol], errors="coerce")
        m = a.notna() & b.notna()
        eq = np.isclose(a[m].values, b[m].values, rtol=1e-3, atol=1e-4)
        rows.append(dict(line=line, orcs_column=ocol, supp_column=scol, n=int(m.sum()), equal_frac=float(eq.mean()),
                         spearman=float(stats.spearmanr(a[m], b[m])[0])))
        if ocol == "SCORE.1":
            fid_genes.append(pd.DataFrame({"line": line, "gene": a[m].index, "orcs": a[m].values, "supp": b[m].values}))
fid = pd.DataFrame(rows)
fid.to_csv(RES / "fidelity.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(fid_genes).sort_values(["line", "gene"]).to_csv(RES / "fidelity_genes.tsv", sep="\t", index=False,
                                                        float_format="%.6g")
N["fidelity_equal_frac_min"] = float(fid.equal_frac.min())
N["fidelity_n_min"] = int(fid.n.min())
# the 3D-minus-2D score is exactly the difference of the two betas
s70 = orcs_raw(2570)
dd = (pd.to_numeric(s70["SCORE.2"]) - pd.to_numeric(s70["SCORE.4"]) - pd.to_numeric(s70["SCORE.1"])).abs()
N["orcs_2570_max_abs_diff_minus_betas"] = float(dd.max())

# ------------------------------------------------------------------ Part C: guide counts on GEO
samples = Path(DL / "geo" / "GSE243882_samples.txt").read_text()
titles = re.findall(r"!Sample_title = (.+)", samples)
N["geo_n_samples"] = len(titles)
N["geo_n_rep1_titles"] = sum(t.strip().endswith("rep1") for t in titles)
N["geo_weeks_in_titles"] = sorted({int(w) for w in re.findall(r"for (\d+) weeks", " ".join(titles))})[0]
assert len(set(re.findall(r"for (\d+) weeks", " ".join(titles)))) == 1

hg = pd.read_csv(PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv", sep="\t", dtype=str,
                 usecols=["symbol", "prev_symbol", "alias_symbol", "entrez_id", "status"])
hg = hg[hg.entrez_id.notna()]
sym2e = dict(zip(hg.symbol, hg.entrez_id.astype(int)))


def unique_map(col):
    t = hg[["entrez_id", col]].dropna()
    t = t.assign(s=t[col].str.split("|")).explode("s")
    t = t[~t.s.isin(sym2e)]
    c = t.groupby("s").entrez_id.nunique()
    t = t[t.s.isin(c.index[c == 1])].drop_duplicates("s")
    return dict(zip(t.s, t.entrez_id.astype(int)))


prev2e, alias2e = unique_map("prev_symbol"), unique_map("alias_symbol")


def to_entrez(g):
    return sym2e.get(g, prev2e.get(g, alias2e.get(g, np.nan)))


COND = {"MCF7": ("MCFT0", "MCFT3_2D", "MCFT3_3D"), "HCC1395": ("HCCT0", "HCCT3_2D", "HCCT3_3D")}
FILE = {"MCF7": "GSE243882_counts_MCF-7.txt.gz", "HCC1395": "GSE243882_counts_HCC1395.txt.gz"}


def gini(x):
    s = np.sort(np.asarray(x, dtype=float))
    n = len(s)
    return float((2 * np.arange(1, n + 1) - n - 1).dot(s) / (n * s.sum()))


def gene_scores(d, lfc, guides=None):
    x = d.assign(v=lfc) if guides is None else d.assign(v=lfc).loc[guides]
    return x.groupby("Gene")["v"].median()


qc_rows, auc_rows, sh_rows, lor_rows, gene_rows = [], [], [], [], []
gscore = {}
for line in BREAST:
    d = pd.read_csv(DL / "geo" / FILE[line], sep="\t")
    t0, c2, c3 = COND[line]
    assert list(d.columns) == ["sgRNA", "Gene", t0, c2, c3], d.columns.tolist()
    N[f"geo_{line}_guides"] = int(len(d))
    g = d["Gene"].astype(str)
    is_nt = g.str.startswith("NonTargetingControlGuideForHuman")
    is_mir = g.str.startswith("hsa-mir") | g.str.startswith("hsa-let")
    is_date = g.str.match(r"^\d{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)$")
    N[f"geo_{line}_nt_guides"] = int(is_nt.sum())
    N[f"geo_{line}_date_symbol_guides"] = int(is_date.sum())
    d["lib"] = d["sgRNA"].str.extract(r"^HGLib([AB])_")[0]
    assert d["lib"].notna().all()
    cpm = {c: d[c] / d[c].sum() * 1e6 for c in (t0, c2, c3)}
    lg = {c: np.log2(cpm[c] + 1) for c in cpm}
    lfc = {"2D_vs_T0": lg[c2] - lg[t0], "3D_vs_T0": lg[c3] - lg[t0], "3D_vs_2D": lg[c3] - lg[c2]}
    # per-sample count checks
    for lab, c in (("T0", t0), ("2D", c2), ("3D", c3)):
        x = d[c].values
        # Gini index of raw counts, and of log-scaled counts as defined by the MAGeCK-VISPR quality checks
        gl = gini(np.log2(x + 1.0))
        qc_rows.append(dict(line=line, sample=lab, total_reads=int(x.sum()), median_reads=float(np.median(x)),
                            frac_zero=float((x == 0).mean()), frac_under10=float((x < 10).mean()), gini=gini(x),
                            gini_log=gl))
        N[f"gini_{line}_{lab}"] = gini(x)
        N[f"gini_log_{line}_{lab}"] = gl
        N[f"total_reads_{line}_{lab}"] = int(x.sum())
        N[f"frac_zero_{line}_{lab}"] = float((x == 0).mean())
        N[f"frac_under10_{line}_{lab}"] = float((x < 10).mean())
        s = np.sort(x.astype(float))
        cum = np.concatenate([[0], np.cumsum(s) / s.sum()])
        q = np.linspace(0, 1, 201)
        lor_rows.append(pd.DataFrame({"line": line, "sample": lab, "guide_frac": q,
                                      "read_frac": np.interp(q, np.linspace(0, 1, len(cum)), cum)}))
    for k, v in lfc.items():
        N[f"nt_sd_{line}_{k}"] = float(v[is_nt].std())
    # gene-level scores from protein-coding gene guides
    pcg = d[~is_nt & ~is_mir & ~is_date].copy()
    keep = pcg.index
    gene_e = pd.Series({gg: to_entrez(gg) for gg in pcg["Gene"].unique()})
    N[f"geo_{line}_genes"] = int(len(gene_e))
    N[f"geo_{line}_genes_mapped"] = int(gene_e.notna().sum())
    gscore[line] = {}
    for variant in ("main", "t0_100"):
        sel = keep if variant == "main" else pcg.index[pcg[t0] >= 100]
        if variant == "t0_100":
            N[f"geo_{line}_guides_t0_100"] = int(len(sel))
        for k, v in lfc.items():
            gs = gene_scores(d, v, sel)
            ge = gs.groupby(gene_e.reindex(gs.index).values).mean()  # Entrez-keyed (rare many-to-one averaged)
            gscore[line][(variant, k)] = gs
            if k != "3D_vs_2D":
                a, ne, nn, _, _ = auroc(ge, CEG, NEG)
                auc_rows.append(dict(line=line, arm=k, variant=variant, auroc=a, n_ess=ne, n_non=nn))
                N[f"auroc_counts_{variant}_{line}_{k}"] = a
                N[f"auroc_counts_{variant}_n_ess_{line}_{k}"] = ne
                N[f"auroc_counts_{variant}_n_non_{line}_{k}"] = nn
    # guide-level depletion of core-essential guides against the spread of non-targeting guides
    ceg_guide = pcg["Gene"].map(to_entrez).isin(CEG)
    for k, v in lfc.items():
        N[f"guide_median_ess_{line}_{k}"] = float(v[keep][ceg_guide.values].median())
        N[f"guide_median_nt_{line}_{k}"] = float(v[is_nt].median())
    # split-half reliability: library A guides against library B guides (genes with >= 2 guides in each half)
    for variant in ("main", "t0_100"):
        sel = keep if variant == "main" else pcg.index[pcg[t0] >= 100]
        for k, v in lfc.items():
            x = pcg.loc[sel].assign(v=v[sel])
            ga = x[x.lib == "A"].groupby("Gene")["v"].agg(["median", "size"])
            gb = x[x.lib == "B"].groupby("Gene")["v"].agg(["median", "size"])
            j = ga.join(gb, lsuffix="_a", rsuffix="_b", how="inner")
            j = j[(j.size_a >= 2) & (j.size_b >= 2)]
            rr = stats.spearmanr(j.median_a, j.median_b)
            lo, hi = spearman_ci(rr[0], len(j))
            sb = 2 * rr[0] / (1 + rr[0])
            sh_rows.append(dict(line=line, score=k, variant=variant, n_genes=len(j), r_half=rr[0], p=rr[1],
                                ci_lo=lo, ci_hi=hi, reliability_6=sb))
            tag = "" if variant == "main" else "t0_100_"
            N[f"split_{tag}r_{line}_{k}"] = float(rr[0])
            N[f"split_{tag}rel6_{line}_{k}"] = float(sb)
            N[f"split_{tag}n_{line}_{k}"] = int(len(j))
            if variant != "main":
                continue
            N[f"split_ci_lo_{line}_{k}"] = lo
            N[f"split_ci_hi_{line}_{k}"] = hi
            N[f"split_p_{line}_{k}"] = float(rr[1])
            ent = pd.Series(j.index.map(to_entrez), index=j.index)
            # without core-essential genes, so that the fitness signal is not carried by them alone
            je = j[~ent.isin(CEG)]
            N[f"split_r_noness_{line}_{k}"] = float(stats.spearmanr(je.median_a, je.median_b)[0])
            # positive control: among reference genes only, where a working screen has a large shared signal
            jr = j[ent.isin(CEG | NEG)]
            N[f"split_r_refgenes_{line}_{k}"] = float(stats.spearmanr(jr.median_a, jr.median_b)[0])
            N[f"split_n_refgenes_{line}_{k}"] = int(len(jr))
            # each half alone still separates essential genes (the halves are not broken)
            if k != "3D_vs_2D":
                for half in ("a", "b"):
                    hh = j[f"median_{half}"].groupby(ent.values).mean()
                    N[f"auroc_half_{half}_{line}_{k}"] = auroc(hh, CEG, NEG)[0]
            gene_rows.append(j.assign(line=line, score=k).reset_index()[["line", "score", "Gene", "median_a",
                                                                          "median_b"]])
    # agreement of the re-scored genes with the deposited MAGeCK scores (same line)
    sup = pd.read_excel(xl, sheet_name=f"{line}_PCGs").drop_duplicates("Gene").set_index("Gene")
    for k, scol in (("3D_vs_2D", f"{line}_3D-2D"), ("2D_vs_T0", f"{line}_2D_beta"), ("3D_vs_T0", f"{line}_3D_beta")):
        gs = gscore[line][("main", k)]
        c = gs.index.intersection(sup.index)
        N[f"counts_vs_supp_spearman_{line}_{k}"] = float(stats.spearmanr(gs[c], sup.loc[c, scol])[0])
        N[f"counts_vs_supp_n_{line}_{k}"] = int(len(c))

pd.DataFrame(qc_rows).to_csv(RES / "counts_qc.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(lor_rows).to_csv(RES / "lorenz.tsv", sep="\t", index=False, float_format="%.6g")
ac = pd.DataFrame(auc_rows)
ac.to_csv(RES / "auroc_counts.tsv", sep="\t", index=False, float_format="%.6g")
for variant in ("main", "t0_100"):
    g = ac[ac.variant == variant]
    N[f"auroc_counts_{variant}_min"] = float(g.auroc.min())
    N[f"auroc_counts_{variant}_max"] = float(g.auroc.max())
sh = pd.DataFrame(sh_rows)
sh.to_csv(RES / "splithalf.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(gene_rows).sort_values(["line", "score", "Gene"]).to_csv(RES / "splithalf_genes.tsv", sep="\t", index=False,
                                                                 float_format="%.5g")

# between-line agreement of the re-scored 3D-versus-2D gene scores, and the ceiling set by within-line reliability
rows = []
for variant in ("main", "t0_100"):
    a, b = gscore["MCF7"][(variant, "3D_vs_2D")], gscore["HCC1395"][(variant, "3D_vs_2D")]
    c = a.index.intersection(b.index)
    rho, p = stats.spearmanr(a[c], b[c])
    lo, hi = spearman_ci(rho, len(c))
    rows.append(dict(source=f"counts_{variant}", n=len(c), spearman=rho, p=p, ci_lo=lo, ci_hi=hi))
    N[f"counts_between_{variant}_spearman"] = float(rho)
    N[f"counts_between_{variant}_p"] = float(p)
    N[f"counts_between_{variant}_n"] = int(len(c))
    N[f"counts_between_{variant}_ci_lo"] = lo
    N[f"counts_between_{variant}_ci_hi"] = hi
for k in ("2D_vs_T0", "3D_vs_T0"):
    a, b = gscore["MCF7"][("main", k)], gscore["HCC1395"][("main", k)]
    c = a.index.intersection(b.index)
    N[f"counts_between_main_{k}_spearman"] = float(stats.spearmanr(a[c], b[c])[0])
rows.append(dict(source="orcs", n=N["orcs_breast_n"], spearman=N["orcs_breast_spearman"], p=N["orcs_breast_p"],
                 ci_lo=N["orcs_breast_ci_lo"], ci_hi=N["orcs_breast_ci_hi"]))
pd.DataFrame(rows).to_csv(RES / "between_lines.tsv", sep="\t", index=False, float_format="%.6g")
rel = [max(N[f"split_rel6_{ln}_3D_vs_2D"], 0.0) for ln in BREAST]
N["ceiling_between_3D_vs_2D"] = float(np.sqrt(rel[0] * rel[1]))
rel = [max(N[f"split_t0_100_rel6_{ln}_3D_vs_2D"], 0.0) for ln in BREAST]
N["ceiling_t0_100_between_3D_vs_2D"] = float(np.sqrt(rel[0] * rel[1]))
relf = [max(N[f"split_rel6_{ln}_2D_vs_T0"], 0.0) for ln in BREAST]
N["ceiling_between_2D_vs_T0"] = float(np.sqrt(relf[0] * relf[1]))
# 95% interval of the 3D-versus-2D ceiling: genes resampled with replacement (the same genes in both lines), split-half
# Spearman, six-guide reliability (negative values set to 0), and ceiling recomputed in each of 2,000 resamples
gh = pd.concat(gene_rows)
gh = gh[gh.score == "3D_vs_2D"].pivot(index="Gene", columns="line", values=["median_a", "median_b"]).dropna()
rng = np.random.default_rng(7)
NB = 2000
cb = np.empty(NB)
for i in range(NB):
    ix = rng.integers(0, len(gh), len(gh))
    rb = []
    for ln in BREAST:
        r_ = stats.spearmanr(gh[("median_a", ln)].values[ix], gh[("median_b", ln)].values[ix])[0]
        rb.append(max(2 * r_ / (1 + r_), 0.0))
    cb[i] = np.sqrt(rb[0] * rb[1])
N["ceiling_between_3D_vs_2D_boot_n"] = NB
N["ceiling_between_3D_vs_2D_boot_genes"] = int(len(gh))
N["ceiling_between_3D_vs_2D_ci_lo"] = float(np.percentile(cb, 2.5))
N["ceiling_between_3D_vs_2D_ci_hi"] = float(np.percentile(cb, 97.5))
N["ceiling_between_3D_vs_2D_boot_frac_zero"] = float((cb == 0).mean())
N["ceiling_between_3D_vs_2D_boot_frac_ge_lung_min"] = float((cb >= N["orcs_lung_spearman_min"]).mean())

(RES / "numbers_01.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
for k in sorted(N):
    print(k, N[k])
