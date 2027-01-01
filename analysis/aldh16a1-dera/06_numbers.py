"""Step 6: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd

from coabund import hgnc
from common import A, dump_json, read_tsv


def r3(x):
    return round(float(x), 3)


def r2(x):
    return round(float(x), 2)


def r1(x):
    return round(float(x), 1)


N = {}

# ------------------------------------------------------------------ CPTAC tumors
t = read_tsv("tumor_pair_models.tsv")
w = t.pivot(index="cohort", columns="model", values="rho")
n = t[t.model == "PP_both_RNAs"].set_index("cohort").n
N["cptac"] = {
    "cohorts": int(len(w)), "tumors": int(n.sum()), "n_min": int(n.min()), "n_max": int(n.max()),
    "pp_median": r3(w.PP_both_RNAs.median()), "pp_min": r3(w.PP_both_RNAs.min()), "pp_max": r3(w.PP_both_RNAs.max()),
    "pp_min_cohort": w.PP_both_RNAs.idxmin(), "pp_positive": int((w.PP_both_RNAs > 0).sum()),
    "pp_no_components_median": r3(w.PP_both_RNAs_no_components.median()),
    "rr_median": r3(w.RR.median()), "rr_min": r3(w.RR.min()), "rr_max": r3(w.RR.max()),
    "forward_median": r3(w.forward.median()), "reverse_median": r3(w.reverse.median()),
    "forward_positive": int((w.forward > 0).sum()),
    "raw_dera_prot_own_rna": r3(w.raw_DERAprot_DERArna.median()),
    "raw_dera_prot_aldh16a1_rna": r3(w.raw_DERAprot_ALDH16A1rna.median()),
    "raw_dera_prot_aldh16a1_prot": r3(w.raw_DERAprot_ALDH16A1prot.median()),
    "hprt1_pp_median": r3(w.control_PP_HPRT1.median()),
}
f = read_tsv("scan_DERAprot_by_rna.tsv")
row = f[f.gene == "ALDH16A1"].iloc[0]
top10 = f.head(10)
N["scan_forward"] = {"rank": int(row["rank"]), "tested": int(len(f)), "rho": r3(row.median_rho),
                     "second_gene": f.gene.iloc[1], "second_rho": r3(f.median_rho.iloc[1]),
                     "third_gene": f.gene.iloc[2], "fourth_gene": f.gene.iloc[3]}
loo = read_tsv("scan_forward_leave_one_out.tsv")
band = hgnc().drop_duplicates("symbol").set_index("symbol").location
N["scan_forward"]["top10_on_19q13"] = int(top10.gene.map(band).fillna("").str.startswith("19q13").sum())
N["scan_forward"]["top4_on_19q13_33"] = int((f.head(4).gene.map(band) == "19q13.33").sum())
N["scan_forward"]["leave_one_out_all_first"] = bool((loo["rank"] == 1).all())
rv = read_tsv("scan_ALDH16A1prot_by_rna.tsv")
row = rv[rv.gene == "DERA"].iloc[0]
N["scan_reverse"] = {"rank": int(row["rank"]), "tested": int(len(rv)), "rho": r3(row.median_rho)}
ps = read_tsv("scan_ALDH16A1rna_by_protein.tsv")
N["scan_protein_side"] = {"dera_rank": int(ps.loc[ps.gene == "DERA", "rank"].iloc[0]), "tested": int(len(ps)),
                          "hprt1_rank": int(ps.loc[ps.gene == "HPRT1", "rank"].iloc[0]),
                          "hprt1_rho": r3(ps.loc[ps.gene == "HPRT1", "median_rho"].iloc[0])}

# ------------------------------------------------------------------ adjacent normal tissue
nm = read_tsv("normal_pair_models.tsv")
nw = nm.pivot(index="cohort", columns="model", values="rho")
nn = nm[nm.model == "PP_both_RNAs"].set_index("cohort").n
N["normal"] = {c: {"n": int(nn[c]), "pp": r3(nw.loc[c, "PP_both_RNAs"]), "forward": r3(nw.loc[c, "forward"]),
                   "reverse": r3(nw.loc[c, "reverse"])} for c in nw.index}
# HPRT1 in the same protein model (no components), as a reference for general co-variation in adjacent tissue
N["normal_hprt1_pp"] = {"min": r3(nw.control_PP_HPRT1.min()), "max": r3(nw.control_PP_HPRT1.max())}

# ------------------------------------------------------------------ cell lines
lp = read_tsv("lines_pair_models.tsv")
ls = read_tsv("lines_scans.tsv")
N["lines"] = {}
for panel in ["CCLE", "ProCan"]:
    m = lp[lp.panel == panel].set_index("model")
    s = ls[ls.panel == panel]
    fw = s[(s.protein == "DERA") & (s.rna == "ALDH16A1")].iloc[0]
    rvv = s[(s.protein == "ALDH16A1") & (s.rna == "DERA")].iloc[0]
    top = s[(s.protein == "DERA")].sort_values("rank").iloc[0]
    N["lines"][panel] = {
        "n": int(m.loc["forward", "n"]), "forward_rho": r3(m.loc["forward", "rho"]), "forward_rank": int(fw["rank"]),
        "forward_tested": int(fw.tested), "top_gene": top.rna, "top_rho": r3(top.rho),
        "reverse_rho": r3(m.loc["reverse", "rho"]), "reverse_rank": int(rvv["rank"]), "reverse_n": int(rvv.n), "reverse_tested": int(rvv.tested),
        "pp": r3(m.loc["PP_both_RNAs", "rho"]), "pp_n": int(m.loc["PP_both_RNAs", "n"]),
        "forward_with_cn": r3(m.loc["forward_with_cn", "rho"]), "reverse_with_cn": r3(m.loc["reverse_with_cn", "rho"]),
        "cn_forward": r3(m.loc["cn_forward", "rho"]), "cn_reverse": r3(m.loc["cn_reverse", "rho"]),
        "cn_negative_control": r3(m.loc["cn_negative_control", "rho"]),
    }
    hp = s[(s.protein == "DERA") & (s.rna == "HPRT1")]
    N["lines"][panel]["hprt1_rank"] = int(hp["rank"].iloc[0])

# ------------------------------------------------------------------ dosage attenuation
at = read_tsv("ccle_attenuation.tsv").set_index("gene")
N["attenuation_ccle"] = {"genes": int(len(at)), "median": r3(at.attenuation.median()),
                         "q75": r3(at.attenuation.quantile(0.75))}
for g in ["DERA", "ALDH16A1"]:
    N["attenuation_ccle"][g] = {"cn_rna": r3(at.loc[g, "cn_rna"]), "cn_prot": r3(at.loc[g, "cn_prot"]),
                                "attenuation": r3(at.loc[g, "attenuation"]), "percentile": r1(at.loc[g, "percentile"]),
                                "n": int(at.loc[g, "n"])}
ta = read_tsv("tumor_cn_attenuation.tsv")
tm = ta.groupby(["gene", "covariates"])[["cn_rna", "cn_prot", "attenuation"]].median()
tall = read_tsv("tumor_cn_attenuation_all_genes.tsv").set_index("gene")
N["attenuation_cptac"] = {"genes": int(len(tall))}
for g in ["DERA", "ALDH16A1"]:
    N["attenuation_cptac"][g] = {"components": r3(tm.loc[(g, "components"), "attenuation"]),
                                 "none": r3(tm.loc[(g, "none"), "attenuation"]),
                                 "cn_rna_components": r3(tm.loc[(g, "components"), "cn_rna"]),
                                 "cn_prot_components": r3(tm.loc[(g, "components"), "cn_prot"]),
                                 "percentile_none": r1(tall.loc[g, "percentile"])}
dd = read_tsv("ccle_dera_deleted.tsv").iloc[0]
N["dera_deleted_line"] = {"cell_line": dd.cell_line, "dera_rank_low": int(dd.DERA_protein_rank_low),
                          "aldh16a1_resid_rank_low": int(dd.ALDH16A1_resid_rank_low), "lines": int(dd.lines),
                          "aldh16a1_resid_z": r2(dd.ALDH16A1_resid_z)}

# ------------------------------------------------------------------ HipSci
g = read_tsv("hipsci_models.tsv")


def hm(model, cov, outcome):
    x = g[(g.model == model) & (g.covariates == cov) & (g.outcome == outcome)].iloc[0]
    out = {"beta": r3(x.beta), "p": float(f"{x.p:.2g}"), "lines": int(x.n), "donors": int(x.donors)}
    if outcome.endswith("Prot"):
        out.update(pct=r1(x.percent_per_allele), lo=r1(x.ci_low_pct), hi=r1(x.ci_high_pct))
    return out


N["hipsci"] = {
    "dera_given_rna": hm("adjusted", "DERA_RNA_adjusted", "D_Prot"),
    "dera_total": hm("adjusted", "total", "D_Prot"),
    "aldh16a1_protein": hm("adjusted", "total", "A_Prot"),
    "aldh16a1_rna": hm("adjusted", "total", "A_RNA"),
    "dera_rna": hm("adjusted", "total", "D_RNA"),
    "hprt1_protein": hm("adjusted", "total", "H_Prot"),
    "dera_both_rnas": hm("adjusted", "both_RNAs", "D_Prot"),
    "dera_plus_aldh16a1_protein": hm("adjusted", "plus_ALDH16A1_protein", "D_Prot"),
    "one_line_per_donor": hm("one_line_per_donor", "DERA_RNA_adjusted", "D_Prot"),
    "extra_covariates": hm("extra_age_channel", "DERA_RNA_adjusted", "D_Prot"),
    "without_smallest_group": hm("without_smallest_group", "DERA_RNA_adjusted", "D_Prot"),
}
gr = read_tsv("hipsci_groups.tsv").set_index("L")
N["hipsci"]["groups"] = {int(k): {"donors": int(v.donors), "lines": int(v.lines)} for k, v in gr.iterrows()}
lo = read_tsv("hipsci_leave_one_donor_out.tsv").set_index("stat")
N["hipsci"]["leave_one_out_max_p"] = float(f"{lo.loc['max', 'p']:.2g}")
pr = read_tsv("hipsci_protein_ranks.tsv").set_index("protein")
N["hipsci"]["proteins_tested"] = int(pr.tested.iloc[0])
N["hipsci"]["rank_dera"] = int(pr.loc["Q9Y315", "rank"])
N["hipsci"]["rank_aldh16a1"] = int(pr.loc["Q8IZ83", "rank"])
N["hipsci"]["rank_hprt1"] = int(pr.loc["P00492", "rank"])

# ------------------------------------------------------------------ interaction resources
oc = read_tsv("opencell_aldh16a1.tsv")
N["opencell"] = {"dera_stoichiometry": r3(oc.interaction_stoichiometry.iloc[0]),
                 "dera_percentile": r1(oc.stoich_percentile.iloc[0]), "interactions": int(oc.all_interactions.iloc[0]),
                 "next_prey": oc.interactor_gene_name.iloc[1],
                 "next_stoichiometry": float(f"{oc.interaction_stoichiometry.iloc[1]:.2g}"), "prey": int(len(oc))}
hu = read_tsv("humap3_complexes.tsv")
two = hu[hu.members == 2].iloc[0]
N["humap3"] = {"pair_complex": two.HuMAP3_ID, "pair_confidence": int(two.ComplexConfidence),
               "complexes_with_both": int(len(hu))}

pl = read_tsv("plasma_dera.tsv").set_index("test")
N["plasma"] = {"rs13394_beta": r3(pl.loc["rs13394_T", "beta"]), "rs13394_se": r3(pl.loc["rs13394_T", "se"]),
               "rs13394_p": r2(pl.loc["rs13394_T", "p"]), "n": int(pl.loc["rs13394_T", "n"]),
               "cis_variants": int(pl.loc["DERA_cis_min_p", "variants"]),
               "cis_min_p": float(f"{pl.loc['DERA_cis_min_p', 'p']:.2g}"),
               "cis_below_1e5": int(pl.loc["DERA_cis_min_p", "below_1e5"])}
ce = read_tsv("coessentiality.tsv").iloc[0]
N["coessentiality"] = {"r": r3(ce.pearson_r), "lines": int(ce.lines), "rank": int(ce.rank_among_dera_partners),
                       "genes": int(ce.genes)}

dump_json(N, A / "numbers.json")
print("numbers.json written")
