"""Step 6: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import A, ARM, CANDIDATES, dump_json, read_tsv


def r3(x):
    return round(float(x), 3)


def r2(x):
    return round(float(x), 2)


N = {}

# ------------------------------------------------------------------ CPTAC tumors: transcriptome scan
counts = read_tsv("prep_counts.tsv")
tum = counts[counts.table == "cptac_Tumor"]
N["cptac_samples"] = {"tumors": int(tum.samples.sum()), "cohorts": int(len(tum)),
                      "n_min": int(tum.samples.min()), "n_max": int(tum.samples.max())}
s = read_tsv("scan_DDX24prot_by_rna.tsv")
first_off = s[s.arm != ARM]["rank"].min()
N["scan"] = {"tested": int(s["tested"].iloc[0]),
             "leading_on_6q": int(first_off - 1),
             "first_off_gene": s[s["rank"] == first_off].gene.iloc[0],
             "first_off_rho": r3(s[s["rank"] == first_off].median_rho.iloc[0]),
             "on_6q_tested": int((s.arm == ARM).sum()),
             "top50_on_6q": int((s.head(50).arm == ARM).sum()),
             "top100_on_6q": int((s.head(100).arm == ARM).sum()),
             "median_6q": r3(s[s.arm == ARM].median_rho.median()),
             "median_other": r3(s[s.arm != ARM].median_rho.median())}
for gname in CANDIDATES:
    row = s[s.gene == gname].iloc[0]
    N["scan"][gname] = {"rho": r3(row.median_rho), "rank": int(row["rank"])}
pc = read_tsv("scan_candidates_by_cohort.tsv")
N["candidates_by_cohort"] = {f"{r.cohort}_{r.rna}": {"rho": r3(r.rho), "rank": int(r.rank_from_most_negative)}
                             for r in pc.itertuples()}
N["candidates_summary"] = {gname: {"top100": int((pc[pc.rna == gname].rank_from_most_negative <= 100).sum()),
                                   "negative": int((pc[pc.rna == gname].rho < 0).sum())} for gname in CANDIDATES}

# ------------------------------------------------------------------ CPTAC tumors: arm scores
a = read_tsv("arm_scores_tumors.tsv")
N["arms_tumors"] = {}
for comp, key in [(True, "components"), (False, "no_components")]:
    w = a[a.components == comp].pivot(index="arm", columns="cohort", values="rho")
    med = w.median(axis=1).sort_values(kind="mergesort")
    N["arms_tumors"][key] = {
        "arms": int(len(med)), "rank_6q": int(med.index.get_loc(ARM)) + 1, "median_6q": r3(med[ARM]),
        "next_arm": med.drop(ARM).index[0], "next_rho": r3(med.drop(ARM).iloc[0]),
        "most_negative_cohorts": int((w.idxmin() == ARM).sum()),
        "by_cohort": {c: r3(v) for c, v in w.loc[ARM].items()},
    }
    if comp:
        N["arms_tumors"][key]["negative_cohorts"] = int((w.loc[ARM] < 0).sum())

# ------------------------------------------------------------------ CPTAC tumors: pair models and DDX24 specificity
p = read_tsv("tumor_pair_models.tsv").dropna(subset=["rho"])
N["pp_tumors"] = {}
for gname in CANDIDATES:
    q = p[p.model == f"PP_{gname}_both_RNAs"]
    N["pp_tumors"][gname] = {"median": r3(q.rho.median()), "cohorts": int(len(q)), "positive": int((q.rho > 0).sum())}
sp = read_tsv("ddx24_specificity_tumors.tsv")
sp["pct"] = 100 * sp.rank_from_most_negative / sp.proteins
N["specificity_tumors"] = {r.cohort: {"rank": int(r.rank_from_most_negative), "proteins": int(r.proteins),
                                      "pct": round(float(r.pct), 1), "rho": r3(r.rho_6q)} for r in sp.itertuples()}
N["specificity_summary"] = {"tumor_top1pct": int((sp.pct <= 1).sum()),
                            "tumor_top5pct": int((sp.pct <= 5).sum())}

# ------------------------------------------------------------------ null of random proteins
nl = read_tsv("null_arm_clustering.tsv")
N["null"] = {"proteins": int(len(nl)), "eligible": int(nl.eligible.iloc[0]),
             "ge8": int((nl.top10_on_modal_arm >= 8).sum()),
             "ge8_pct": round(100 * float((nl.top10_on_modal_arm >= 8).mean()), 1),
             "all10": int((nl.top10_on_modal_arm == 10).sum()),
             "median_top10": r2(nl.top10_on_modal_arm.median()),
             "as_strong": int((nl.most_negative_rho <= s.median_rho.iloc[0]).sum()),
             "strongest": r3(nl.most_negative_rho.min())}

# ------------------------------------------------------------------ cell lines
ls = read_tsv("lines_rna_scans.tsv")
la = read_tsv("arm_scores_lines.tsv")
lm = read_tsv("lines_models.tsv")
lsp = read_tsv("ddx24_specificity_lines.tsv")
lines_n = {"CCLE": int(counts[counts.table == "lines_CCLE"].samples.iloc[0]),
           "ProCan": int(counts[counts.table == "lines_ProCan"].samples.iloc[0])}
N["lines"] = {}
for panel in ["CCLE", "ProCan"]:
    t = ls[ls.panel == panel].sort_values("rank")
    d = {"lines": lines_n[panel], "tested": int(t.tested.iloc[0]),
         "top": t.rna.iloc[0], "top_rho": r3(t.rho.iloc[0]),
         "top10_on_6q": int((t[t["rank"] <= 10].arm == ARM).sum())}
    for gname in CANDIDATES:
        row = t[t.rna == gname].iloc[0]
        d[gname] = {"rho": r3(row.rho), "rank": int(row["rank"])}
    for score in ["rna", "cn_mean", "cn_median"]:
        q = la[(la.panel == panel) & (la.score == score)].sort_values("rho", kind="mergesort").reset_index(drop=True)
        i6 = q.index[q.arm == ARM][0]
        nxt = q.drop(i6).iloc[0]
        d[score] = {"arms": int(len(q)), "rank_6q": int(i6) + 1, "rho_6q": r3(q.loc[i6, "rho"]),
                    "genes_6q": int(q.loc[i6, "genes"]), "n": int(q.loc[i6, "n"]),
                    "next_arm": nxt.arm, "next_rho": r3(nxt.rho)}
    m = lm[lm.panel == panel].set_index("model")
    d["cn_mean_adj_candidates"] = r3(m.loc["cn_mean_6q_adj_TSPYL1_HDAC2_RNA", "rho"])
    d["cn_median_adj_candidates"] = r3(m.loc["cn_median_6q_adj_TSPYL1_HDAC2_RNA", "rho"])
    for gname in CANDIDATES:
        d[f"pp_{gname}"] = r3(m.loc[f"PP_{gname}_both_RNAs", "rho"])
        d[f"pp_{gname}_n"] = int(m.loc[f"PP_{gname}_both_RNAs", "n"])
    r = lsp[lsp.panel == panel].iloc[0]
    d["specificity"] = {"rank": int(r.rank_from_most_negative), "proteins": int(r.proteins),
                        "pct": round(100 * float(r.rank_from_most_negative / r.proteins), 1), "rho": r3(r.rho_6q)}
    N["lines"][panel] = d

dump_json(N, A / "numbers.json")
print("numbers.json written")
