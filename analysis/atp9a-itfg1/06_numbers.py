"""Step 6: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import A, dump_json, read_tsv


def r3(x):
    return round(float(x), 3)


def r2(x):
    return round(float(x), 2)


def r1(x):
    return round(float(x), 1)


N = {}

# ------------------------------------------------------------------ CPTAC tumors
t = read_tsv("tumor_models.tsv")
w = t.pivot(index="cohort", columns="model", values="rho")
nn = t[t.model == "forward"].set_index("cohort").n
N["cptac"] = {
    "cohorts": int(len(w)), "tumors": int(nn.sum()), "n_min": int(nn.min()), "n_max": int(nn.max()),
    "forward_median": r3(w.forward.median()), "forward_min": r3(w.forward.min()), "forward_max": r3(w.forward.max()),
    "forward_min_cohort": w.forward.idxmin(), "forward_max_cohort": w.forward.idxmax(),
    "forward_positive": int((w.forward > 0).sum()),
    "forward_adj_atp9b_median": r3(w.forward_adj_ATP9B.median()),
    "paralog_median": r3(w.paralog.median()), "paralog_adj_atp9a_median": r3(w.paralog_adj_ATP9A.median()),
    "reverse_median": r3(w.reverse.median()),
    "pp_median": r2(w.PP_both_RNAs.median()), "pp_positive": int((w.PP_both_RNAs > 0).sum()),
    "atp9a_above_atp9b": int((w.forward > w.paralog).sum()),
    "paralog_by_cohort": {c: r3(v) for c, v in w.paralog.items()},
}
f = read_tsv("scan_ITFG1prot_by_rna.tsv").set_index("gene")
N["scan_forward"] = {"tested": int(f["tested"].iloc[0]), "atp9a_rank": int(f.loc["ATP9A", "rank"]),
                     "atp9a_rho": r3(f.loc["ATP9A", "median_rho"]), "atp9b_rank": int(f.loc["ATP9B", "rank"]),
                     "atp9b_rho": r3(f.loc["ATP9B", "median_rho"]), "second_gene": f.index[1],
                     "second_rho": r3(f.median_rho.iloc[1])}
rv = read_tsv("scan_ATP9Aprot_by_rna.tsv").set_index("gene")
N["scan_reverse"] = {"tested": int(rv["tested"].iloc[0]), "itfg1_rank": int(rv.loc["ITFG1", "rank"]),
                     "itfg1_rho": r3(rv.loc["ITFG1", "median_rho"]), "cohorts": int(rv["cohorts"].iloc[0])}
ps = read_tsv("scan_ATP9Arna_by_protein.tsv").set_index("gene")
N["scan_protein_side"] = {"tested": int(ps["tested"].iloc[0]), "itfg1_rank": int(ps.loc["ITFG1", "rank"]),
                          "itfg1_rho": r3(ps.loc["ITFG1", "median_rho"]), "second_gene": ps.index[1],
                          "second_rho": r3(ps.median_rho.iloc[1]),
                          **{f"{g.lower()}_rank": int(ps.loc[g, "rank"]) for g in ["TFRC", "SLC2A1", "ITGB1"]}}
pc = read_tsv("forward_rank_by_cohort.tsv")
a = pc[pc.rna == "ATP9A"].set_index("cohort")
N["by_cohort"] = {c: {"rho": r3(v.rho), "rank": int(v["rank"]), "tested": int(v.tested)} for c, v in a.iterrows()}
N["by_cohort_summary"] = {"rank1": int((a["rank"] == 1).sum()), "top50": int((a["rank"] <= 50).sum())}

# ------------------------------------------------------------------ protein coupling in tumors and adjacent normals
cp = read_tsv("protein_coupling.tsv")
tum = cp[(cp.tissue == "Tumor") & (cp.partner == "ATP9A")]
tumb = cp[(cp.tissue == "Tumor") & (cp.partner == "ATP9B")].dropna(subset=["rho_3_components"])
N["protein_coupling"] = {
    "tumor_atp9a_median": r3(tum.rho_3_components.median()), "tumor_atp9b_median": r3(tumb.rho_3_components.median()),
    "normal": {f"{r.cohort}_{r.partner}": {"rho": r3(r.rho_3_components), "n": int(r.n)}
               for r in cp[cp.tissue == "Normal"].dropna(subset=["rho_3_components"]).itertuples()},
}

# ------------------------------------------------------------------ cell lines
L = read_tsv("lines_models.tsv")
sc = read_tsv("lines_rna_scans.tsv")
pr = read_tsv("lines_protein_scans.tsv")
pcounts = read_tsv("prep_counts.tsv")
N["procan_lines"] = int(pcounts[pcounts.table == "lines_ProCan"].samples.iloc[0])
N["lines"] = {}
for panel in ["CCLE", "ProCan"]:
    m = L[L.panel == panel].set_index("model")
    s = sc[sc.panel == panel].set_index("rna")
    p = pr[pr.panel == panel].set_index("protein")
    d = {k: r3(m.loc[k, "rho"]) for k in m.index}
    d.update({f"{k}_n": int(m.loc[k, "n"]) for k in m.index})
    d.update({"atp9a_rank": int(s.loc["ATP9A", "rank"]), "atp9b_rank": int(s.loc["ATP9B", "rank"]),
              "rna_tested": int(s["tested"].iloc[0]), "proteins_tested": int(p["tested"].iloc[0]),
              "second_rna": s.sort_values("rank").index[1], "second_rna_rho": r3(s.sort_values("rank").rho.iloc[1])})
    for g in ["ITFG1", "ATP9B", "TFRC", "SLC2A1", "ITGB1"]:
        if g in p.index:
            d[f"protein_rank_{g.lower()}"] = int(p.loc[g, "rank"])
            d[f"protein_rho_{g.lower()}"] = r3(p.loc[g, "rho"])
    N["lines"][panel] = d
ccle = sc[sc.panel == "CCLE"].sort_values("rank").head(10)
N["lines"]["CCLE"]["top10_on_20q"] = int((ccle.arm == "20q").sum())
cnr = read_tsv("lines_cn_region.tsv").set_index(["panel", "group"])   # ATP9A copy number against its 20q neighbors
for panel in ["CCLE", "ProCan"]:
    N["lines"][panel]["cn_region"] = {"lines": int(cnr.loc[(panel, "20q"), "lines"]),
                                      "genes_20q": int(cnr.loc[(panel, "20q"), "genes"]),
                                      "rho_20q": r2(cnr.loc[(panel, "20q"), "median_rho"]),
                                      "rho_other": r2(cnr.loc[(panel, "other arms"), "median_rho"])}

# ------------------------------------------------------------------ normal tissue (eGTEx) and ProteomeHD
eg = read_tsv("egtex_atp9a_itfg1.tsv").set_index("tissue")
N["egtex"] = {t: {"rho": r2(eg.loc[t, "rho_ATP9A"]), "n": int(eg.loc[t, "n"])} for t in eg.index if t != "pooled"}
N["egtex"]["pooled"] = {"rho": r3(eg.loc["pooled", "rho_ATP9A"]), "se": r3(eg.loc["pooled", "z_se"]),
                        "rank": int(eg.loc["pooled", "rank_ATP9A"]), "tested": int(eg.loc["pooled", "transcripts"]),
                        "atp9b_rho": r3(eg.loc["pooled", "rho_ATP9B"]), "samples": int(eg.loc["pooled", "n"])}
cal = read_tsv("egtex_own_rna_calibration.tsv")
N["egtex"]["own_rna_median_min"] = r2(cal.median_own_rna_rho.min())
N["egtex"]["own_rna_median_max"] = r2(cal.median_own_rna_rho.max())
N["egtex"]["own_rna_itfg1"] = {r.tissue: r2(r.own_rna_rho_ITFG1) for r in cal.itertuples()}
ph = read_tsv("proteomehd_atp9a.tsv").set_index("protein")
N["proteomehd"] = {"itfg1_rho": r3(ph.loc["ITFG1", "rho"]), "shared": int(ph.loc["ITFG1", "shared_experiments"]),
                   "rank": int(ph.loc["ITFG1", "rank"]), "tested": int(ph.loc["ITFG1", "tested"]),
                   "experiments": int(ph.loc["ITFG1", "experiments"]),
                   "top_pct": r1(100 * ph.loc["ITFG1", "rank"] / ph.loc["ITFG1", "tested"])}

dump_json(N, A / "numbers.json")
print("numbers.json written")
