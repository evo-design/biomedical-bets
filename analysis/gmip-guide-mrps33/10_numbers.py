"""Collect every number shown on the page into numbers.json (rounded as displayed, plus the raw values)."""
import json
import sys
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def j(name):
    return json.loads((R / name).read_text())


K, P, T, O, X, C = (j("k562_summary.json"), j("rpe1_summary.json"), j("tables_summary.json"), j("orion_summary.json"),
                    j("xaira_summary.json"), j("scope_summary.json"))
seed = pd.read_csv(R / "seed_sites.tsv", sep="\t")
hits = pd.read_csv(R / "scope_proximal_hits.tsv", sep="\t")
r2, r3 = (lambda v: round(v, 2)), (lambda v: round(v, 3))
N = {}

# ---------------------------------------------------------------- the guide and the site
gA = seed[(seed.gene == "GMIP") & (seed.guide == "A") & (seed.locus == "MRPS33")].iloc[0]
gB = seed[(seed.gene == "GMIP") & (seed.guide == "B") & (seed.locus == "MRPS33")].iloc[0]
p2A = seed[(seed.pair.str.contains("PDLIM2_P2")) & (seed.guide == "A") & (seed.locus == "MRPS33")].iloc[0]
p2B = seed[(seed.pair.str.contains("PDLIM2_P2")) & (seed.guide == "B") & (seed.locus == "MRPS33")].iloc[0]
p1 = seed[(seed.pair.str.contains("PDLIM2_P1")) & (seed.locus == "MRPS33")]
mB = seed[(seed.gene == "MRPS33") & (seed.guide == "B") & (seed.locus == "MRPS33")].iloc[0]
arl2 = seed[(seed.gene == "GMIP") & (seed.locus == "ARL2")].iloc[0]
elf3 = seed[(seed.gene == "GMIP") & (seed.locus == "ELF3")].iloc[0]
m_arl2 = seed[(seed.gene == "MRPS33") & (seed.guide == "B") & (seed.locus == "ARL2")].iloc[0]
N["seed"] = dict(
    guideA_spacer=gA.spacer, guideA_seed=int(gA.seed_len), guideA_mismatches=int(gA.mismatches), guideA_pam=gA.pam,
    guideA_rel=int(gA.rel_tss), guideA_rel_abs=abs(int(gA.rel_tss)), site=gA.site,
    site_from=int(gA.rel_tss) - 19, pam_to=int(gA.rel_tss) + 3, arl2_rel_abs=abs(int(arl2.rel_tss)), guideB_seed=int(gB.seed_len),
    mrps33_guideB_is_site=bool(mB.seed_len == 20 and mB.rel_tss == gA.rel_tss),
    site_guide_activity=r2(T["mrps33_site_guide_activity"]), site_guide_rank=T["mrps33_site_guide_rank"],
    site_guides_scored=T["mrps33_guides_scored"],
    pdlim2_p2A_seed=int(p2A.seed_len), pdlim2_p2A_rel=int(p2A.rel_tss), pdlim2_p2A_rel_abs=abs(int(p2A.rel_tss)),
    pdlim2_p2A_pam=p2A.pam, pdlim2_p2A_site=p2A.site, pdlim2_p2B_seed=int(p2B.seed_len),
    pdlim2_p1_max_seed=int(p1.seed_len.max()),
    arl2_seed=int(arl2.seed_len), arl2_rel=int(arl2.rel_tss), arl2_pam=arl2.pam,
    elf3_seed=int(elf3.seed_len), elf3_rel=int(elf3.rel_tss), elf3_pam=elf3.pam,
    mrps33_guide_arl2_seed=int(m_arl2.seed_len))

# ---------------------------------------------------------------- K562 genome-wide
N["k562"] = dict(
    n_targets=K["n_targets"], n_rows=K["n_rows_targeting"], gmip_ncells=K["GMIP_ncells"],
    gmip_control_expr=r3(K["GMIP_control_expr"]), gmip_control_expr_raw=K["GMIP_control_expr"],
    gmip_measured=K["GMIP_measured_as_feature"],
    r_mrps35=r2(K["r_GMIP_MRPS35_top2000"]), r_mrps21=r2(K["r_GMIP_MRPS21_top2000"]),
    r_mrps28=r2(K["r_GMIP_MRPS28_top2000"]), r_mrps33=r2(K["r_GMIP_MRPS33_top2000"]),
    z_mtco3=r2(K["z_GMIP_MT-CO3"]), z_mtco1=r2(K["z_GMIP_MT-CO1"]), z_mtnd3=r2(K["z_GMIP_MT-ND3"]),
    z_mrps33=r2(K["z_GMIP_MRPS33"]), rank_mrps33=K["MRPS33_rank_GMIP"],
    z_mrps33_self=r2(K["MRPS33_z_self"]), z_mrps33_pabpc4=r2(K["MRPS33_lowest3"][1][1]),
    ssu_other_n=K["MRPS33_other_ssu_n"], ssu_other_median=r2(K["MRPS33_other_ssu_median"]),
    ssu_other_median_raw=K["MRPS33_other_ssu_median"], ssu_other_median3=r3(K["MRPS33_other_ssu_median"]), ssu_other_min=r2(K["MRPS33_other_ssu_min"]),
    ssu_other_max=r2(K["MRPS33_other_ssu_max"]),
    pct_mrps33=round(100 * K["MRPS33_pct_GMIP"], 2),
    n_phenotypic=K["n_phenotypic"], n_phenotypic_other=K["n_phenotypic"] - 1,
    n_mrps_phenotypic=K["n_mrps_phenotypic"], meanr_gmip=r2(K["meanr_GMIP"]),
    meanr_rank=K["meanr_rank_GMIP_non_mrps"], meanr_n_non=K["meanr_n_non_mrps"],
    meanr_next=K["meanr_next3"][0][0], meanr_next_r=r2(K["meanr_next3"][0][1]),
    meanr_median_non=r2(K["meanr_median_non_mrps"]), meanr_median_mrps=r2(K["meanr_median_mrps"]),
    top20_n_mrps=K["top20_n_mrps"],
    frac_targets_lower_expr=round(100 * K["control_expr_frac_targets_below_GMIP"]))
pr = K["pairs"]
p2 = pr["6187_PDLIM2_P2_ENSG00000120913"]
p1k = pr["6186_PDLIM2_P1_ENSG00000120913"]
N["k562_pdlim2"] = dict(
    p2_ncells=p2["n_cells"], p2_mrps33=r2(p2["mrps33_z"]), p2_rank=p2["rank_low_all_rows"], n_rows=p2["n_rows"],
    p2_below_max_cells=p2["max_cells_rows_below"],
    p2_r_mrps35=r2(p2["r_MRPS35_top2000"]), p2_mtco3=r2(p2["mt_co3_z"]), p2_pdlim2=r2(p2["pdlim2_z"]),
    p1_ncells=p1k["n_cells"], p1_mrps33=r2(p1k["mrps33_z"]), p1_r_mrps35=r2(p1k["r_MRPS35_top2000"]),
    p1_pdlim2=r2(p1k["pdlim2_z"]))

# ---------------------------------------------------------------- RPE1
N["rpe1"] = dict(n_targets=P["n_targets"], gmip_ncells=P["GMIP_ncells"], z_mrps33=r2(P["MRPS33_z_GMIP"]),
                 rank_mrps33=P["MRPS33_rank_GMIP"], pct=round(100 * P["MRPS33_pct_GMIP"], 1),
                 z_self=r2(P["MRPS33_z_self"]), ssu_n=P["MRPS33_other_ssu_n"], ssu_median=r2(P["MRPS33_other_ssu_median"]),
                 mtco3=r2(P["MT-CO3_z_GMIP"]))

# ---------------------------------------------------------------- X-Atlas/Orion DE tables
for cell in ["hct116", "hek293t"]:
    d = O[cell]
    N[cell] = dict(n_targets=d["n_targets"], mrps33=r2(d["MRPS33"]["gmip_log2fc"]), mrps33_rank=d["MRPS33"]["rank_low"],
                   mrps33_n_ranked=d["MRPS33"]["n_ranked"], gmip_ncells=d["MRPS33"]["gmip_ncells"],
                   ssu_n=d["MRPS33"]["ssu_n"], ssu_median=r2(d["MRPS33"]["ssu_median"]),
                   ssu_median3=r3(d["MRPS33"]["ssu_median"]), ssu_min=r2(d["MRPS33"]["ssu_min"]),
                   arl2=r2(d["ARL2"]["gmip_log2fc"]), arl2_rank=d["ARL2"]["rank_low"])
    if "ELF3" in d:
        N[cell].update(elf3=r2(d["ELF3"]["gmip_log2fc"]), elf3_rank=d["ELF3"]["rank_low"])
    N[cell]["mrps33_padj"] = d["MRPS33"]["gmip_p_adj"]

# ---------------------------------------------------------------- HCT116 guide pairs (same-site test)
N["xaira"] = dict(
    n_targeting_pairs=X["n_targeting_pairs"], n_cells=X["n_cells"], n_ntc_cells=X["n_ntc_cells"],
    ctrl_mrps33=r2(X["MRPS33"]["MRPS33"]), ctrl_ncells=X["MRPS33"]["n_cells"],
    p2_mrps33=r2(X["PDLIM2_P2"]["MRPS33"]), p2_rank=X["PDLIM2_P2"]["MRPS33_rank_low"],
    p2_rank_ge50=X["PDLIM2_P2"]["MRPS33_rank_low_ge50"], n_ge50=X["n_pairs_ge50_excl_MRPS33"],
    n_ref_pairs=X["n_ref_pairs_excl_MRPS33"],
    p2_ncells=X["PDLIM2_P2"]["n_cells"], p2_pdlim2=r2(X["PDLIM2_P2"]["PDLIM2"]),
    p1_mrps33=r2(X["PDLIM2_P1"]["MRPS33"]), p1_ncells=X["PDLIM2_P1"]["n_cells"], p1_pdlim2=r2(X["PDLIM2_P1"]["PDLIM2"]),
    gmip_mrps33=r2(X["GMIP"]["MRPS33"]), gmip_rank_ge50=X["GMIP"]["MRPS33_rank_low_ge50"],
    gmip_ncells=X["GMIP"]["n_cells"], gmip_gmip=r2(X["GMIP"]["GMIP"]), gmip_arl2=r2(X["GMIP"]["ARL2"]),
    gmip_elf3=r2(X["GMIP"]["ELF3"]), p2_arl2=r2(X["PDLIM2_P2"]["ARL2"]), p2_elf3=r2(X["PDLIM2_P2"]["ELF3"]),
    pct1=r2(X["MRPS33_pct1_threshold"]), below_p2_max_cells=X["below_P2_max_cells"], call=X["call"],
    ctrl_arl2=r2(X["MRPS33"]["ARL2"]), ctrl_elf3=r2(X["MRPS33"]["ELF3"]))
# mitochondrially encoded transcripts in HCT116 (the K562 fall in MT-CO3 is not seen here)
MT = ("MT-CO1", "MT-CO3", "MT-ND3")
for k, key in (("gmip", "GMIP"), ("ctrl", "MRPS33"), ("p2", "PDLIM2_P2")):
    vals = [X[key][g] for g in MT]
    N["xaira"][f"{k}_mt_min"], N["xaira"][f"{k}_mt_max"] = r2(min(vals)), r2(max(vals))

# ---------------------------------------------------------------- growth and knockout
gr = T["growth"]
N["growth"] = dict(
    gmip=r2(gr["GMIP_+_19754312.23-P1P2|GMIP_+_19754405.23-P1P2"]["dual_mean"]),
    mrps33=r2(gr["MRPS33_+_140714704.23-P1P2|MRPS33_-_140714768.23-P1P2"]["dual_mean"]),
    pdlim2_p2=r2(gr["PDLIM2_-_22436657.23-P2|PDLIM2_-_22436722.23-P2"]["dual_mean"]),
    pdlim2_p1=r2(gr["PDLIM2_+_22446866.23-P1|PDLIM2_-_22446840.23-P1"]["dual_mean"]),
    pct_pairs_below_gmip=round(100 * T["growth_frac_pairs_below_GMIP"], 1), n_pairs=T["growth_n_pairs"],
    depmap_gmip=r2(T["depmap_GMIP_mean"]), depmap_n=T["depmap_GMIP_n"],
    depmap_gmip_frac_lt=T["depmap_GMIP_frac_lt_-0.5"])
N["published"] = dict(rows=T["published_rows"], gmip_rows=T["published_rows_gmip"],
                      pdlim2_mrps33_listed=len(T["published_pdlim2_mrps33"]) > 0)
cl = T["table_s3_gmip"][0]
N["table_s3"] = dict(cluster=cl["cluster"], annotation=cl["best_description"], gmip_nearby=cl["in_nearby"],
                     n_members=cl["n_members"], n_nearby=cl["n_nearby"], n_mrps=cl["n_mrps_in_cluster"],
                     n_clusters=T["table_s3_n_clusters"], n_notes=len(T["table_s3_notes_nonempty"]))

# ---------------------------------------------------------------- scope
s11, s13, sa = C["stratum_11-12"], C["stratum_13-16"], C["stratum_all"]
mito = hits[hits.x_symbol.str.match(r"^(MRP[SL]\d|DAP3$|PTCD3$|AURKAIP1$|CHCHD1$)")]
be = hits[hits.barely_expressed]
ex = hits[hits.target_control_expr >= 0.1]
no_expr = hits[hits.target_control_expr.isna()]   # targets without a control expression value
N["scope"] = dict(
    n_guides=2 * C["n_pairs_library"], n_pairs=C["n_pairs_library"], n_phenotypic=C["n_phenotypic_rows"],
    p11_tuples=s11["proximal_tuples"], p11_hits=s11["proximal_hit_tuples"], p11_perts=s11["proximal_hit_perturbations"],
    p11_rate=round(100 * s11["proximal_rate"], 1), d11_tuples=s11["distal_tuples"], d11_hits=s11["distal_hit_tuples"],
    d11_rate=round(100 * s11["distal_rate"], 2), e11=round(s11["expected_proximal_hits"], 1),
    x11=round(s11["excess"]),
    p13_tuples=s13["proximal_tuples"], p13_hits=s13["proximal_hit_tuples"], p13_rate=round(100 * s13["proximal_rate"], 1),
    d13_tuples=s13["distal_tuples"], d13_hits=s13["distal_hit_tuples"], d13_rate=round(100 * s13["distal_rate"], 2),
    all_perts=sa["proximal_hit_perturbations"], all_tuples=sa["proximal_hit_tuples"],
    all_pct=round(100 * sa["proximal_hit_perturbations"] / C["n_phenotypic_rows"], 1), all_excess=round(sa["excess"]),
    barely_perts=int(be.pair.nunique()), barely_in_table=int(be.in_published_table.sum()),
    barely_pairs_any_row=C["barely_expressed_pairs_with_any_published_row"],
    no_expr_perts=int(no_expr.pair.nunique()), no_expr_targets=sorted(no_expr.target.unique().tolist()),
    expr_known_perts=int(hits[hits.target_control_expr.notna()].pair.nunique()),
    expressed_perts=int(ex.pair.nunique()), expressed_perts_in_table=int(ex.groupby("pair").in_published_table.any().sum()),
    tuples_in_table=C["proximal_hits_in_published_table"], table_rows=C["hartman_rows"],
    mito_perts=int(mito.pair.nunique()), mito_tuples=int(len(mito)),
    calib_hit=bool(C["calibration_GMIP_MRPS33"][0]["hit"]))
(A / "numbers.json").write_text(json.dumps(N, indent=1) + "\n")
print(json.dumps(N, indent=1))
