"""Collect every number shown on the page into analysis/rasgef1c-microglia/numbers.json.

Reads the tables written by steps 01-04 in results/ and adds derived values (ratios, ranges, percentages). Rounding is
left to the text; tools/check_numbers.py compares at the precision shown. No network, no randomness.
"""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, PSEUDO, MONO_MAC

SHORT = ["FTL", "ACTB", "AIF1", "TYROBP", "FCER1G"]   # short, abundant cytoplasmic transcripts (capture check)


def f(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return float(x)
    return x


def hpa():
    t = pd.read_csv(RES / "hpa_single_cell_type.tsv", sep="\t").set_index("gene")
    top = pd.read_csv(RES / "hpa_top_cell_types.tsv", sep="\t").set_index("Cell type")["nCPM"]
    imm = pd.read_csv(RES / "hpa_immune_cell.tsv", sep="\t", index_col=0)
    my = imm[imm.myeloid]
    out = {f"{g}_{k}": f(t.loc[g, k]) for g in t.index for k in ["microglia_nCPM", "periph_max_nCPM", "ratio"]}
    out["RASGEF1C_periph_max_type"] = t.loc["RASGEF1C", "periph_max_type"]
    out["RASGEF1C_microglia_rank"] = f(t.loc["RASGEF1C", "microglia_rank"])
    out["n_cell_types"] = f(t.loc["RASGEF1C", "n_cell_types"])
    out["schwann_nCPM"] = f(top["schwann cells"])
    out["excitatory_neurons_nCPM"] = f(top["brain excitatory neurons"])
    out["blood_myeloid_RASGEF1C_max_nTPM"] = f(my.RASGEF1C.max())
    out["blood_myeloid_RASGEF1C_min_nTPM"] = f(my.RASGEF1C.min())
    out["blood_classical_monocyte_RASGEF1C_nTPM"] = f(imm.loc["classical monocyte", "RASGEF1C"])
    out["n_blood_myeloid_types"] = int(len(my))
    cap = pd.read_csv(RES / "hpa_capture.tsv", sep="\t").set_index("gene")
    short = cap.loc[SHORT, "microglia_over_kupffer"]
    out["capture_short_microglia_over_kupffer_min"] = f(short.min())
    out["capture_short_microglia_over_kupffer_max"] = f(short.max())
    for g in SHORT:
        out[f"capture_{g}_microglia_over_kupffer"] = f(cap.loc[g, "microglia_over_kupffer"])
    return out


def census():
    r = pd.read_csv(RES / "census_matched_ratios.tsv", sep="\t")
    med = pd.read_csv(RES / "census_group_medians.tsv", sep="\t")
    infl = pd.read_csv(RES / "census_nucleus_inflation.tsv", sep="\t").set_index("gene")
    inf = pd.read_csv(RES / "census_inflamed.tsv", sep="\t", keep_default_na=False)
    pb = pd.read_csv(RES / "census_pseudobulk.tsv", sep="\t", keep_default_na=False)
    wd = pd.read_csv(RES / "census_within_dataset.tsv", sep="\t")
    cul = pd.read_csv(RES / "census_culture.tsv", sep="\t")
    out = {}
    for comp, tag in [("all peripheral myeloid", "all"), ("monocytes and macrophages", "monomac")]:
        for _, q in r[r.comparison == comp].iterrows():
            k = f"{tag}_{q.suspension}_{q.gene}"
            for c in ["microglia_median", "worst_median", "ratio", "ci_low", "ci_high", "n_microglia_pseudobulks",
                      "n_microglia_datasets", "n_microglia_cells", "n_peripheral_pseudobulks", "n_peripheral_datasets",
                      "n_peripheral_cells"]:
                out[f"{k}_{c}"] = f(q[c])
            out[f"{k}_worst_group"] = q.worst_group
    for _, q in med[med.comparison == "all peripheral myeloid"].iterrows():
        k = f"median_{q.suspension}_{q.group.replace(' ', '_')}"
        out[f"{k}_RASGEF1C"] = f(q.RASGEF1C_median)
        out[f"{k}_n_pseudobulks"] = f(q.n_pseudobulks)
        out[f"{k}_n_cells"] = f(q.n_cells)
    # assay-matched ratio range for RASGEF1C (cells and nuclei)
    rr = r[(r.comparison == "all peripheral myeloid") & (r.gene == "RASGEF1C")].set_index("suspension")
    out["RASGEF1C_matched_ratio_min"] = f(rr.ratio.min())
    out["RASGEF1C_matched_ratio_max"] = f(rr.ratio.max())
    ctrl = r[(r.comparison == "all peripheral myeloid") & r.gene.isin(["TREM2", "CD33"])]
    out["TREM2_CD33_matched_ratio_max"] = f(ctrl.ratio.max())
    # nuclear capture in peripheral monocytes and macrophages
    for g in ["RASGEF1C", "TREM2", "CD33", "DPYD", "PLXDC2", "ACTB", "FTL", "LYZ"]:
        out[f"inflation_{g}_cell_median"] = f(infl.loc[g, "cell_median"])
        out[f"inflation_{g}_nucleus_median"] = f(infl.loc[g, "nucleus_median"])
        out[f"inflation_{g}_ratio"] = f(infl.loc[g, "nucleus_over_cell"])
    out["inflation_short_min"] = f(infl.loc[SHORT, "nucleus_over_cell"].min())
    out["inflation_short_max"] = f(infl.loc[SHORT, "nucleus_over_cell"].max())
    out["inflation_n_nucleus"] = f(infl.n_nucleus.iloc[0])
    out["inflation_n_cell"] = f(infl.n_cell.iloc[0])
    # inflamed or diseased peripheral monocytes and macrophages (single cells, tissue)
    ic = inf[(inf.suspension == "cell") & (inf.side == "peripheral")]
    dis = ic[ic.disease != "normal"]
    out["inflamed_cell_n_diseases"] = int(len(dis))
    out["inflamed_cell_n_pseudobulks"] = f(dis.n_pseudobulks.sum())
    out["inflamed_cell_n_cells"] = f(dis.n_cells.sum())
    out["inflamed_cell_n_datasets"] = int(pb[(pb.suspension_type == "cell") & (pb.tissue_type == "tissue")
                                             & (pb.side == "peripheral") & pb.group.isin(MONO_MAC)
                                             & (pb.disease != "normal")].dataset_id.nunique())
    sel = pb[(pb.suspension_type == "cell") & (pb.tissue_type == "tissue") & (pb.side == "peripheral")
             & pb.group.isin(MONO_MAC) & (pb.disease != "normal")]
    out["inflamed_cell_pseudobulk_median"] = f(sel.RASGEF1C.median())
    out["inflamed_cell_pseudobulk_max"] = f(sel.RASGEF1C.max())
    out["inflamed_cell_pseudobulk_q90"] = f(sel.RASGEF1C.quantile(0.9))
    top = sel.sort_values(["RASGEF1C", "dataset_id"], ascending=[False, True]).iloc[0]
    out["inflamed_cell_max_disease"] = top.disease
    out["inflamed_cell_max_cell_type"] = top.cell_type
    nm = ic[ic.disease == "normal"].iloc[0]
    out["healthy_cell_monomac_median"] = f(nm.RASGEF1C_median)
    mgn = inf[(inf.suspension == "cell") & (inf.side == "microglia") & (inf.disease == "normal")].iloc[0]
    out["healthy_cell_microglia_median"] = f(mgn.RASGEF1C_median)
    out["inflamed_cell_max_over_microglia_pct"] = 100 * f(sel.RASGEF1C.max()) / f(mgn.RASGEF1C_median)
    out["inflamed_cell_frac_below_1cpm_pct"] = 100 * f((sel.RASGEF1C < 1).mean())
    # primary threshold: the claim fails if a disease group of monocytes and macrophages reaches a third of the
    # healthy microglial median (keys prefixed K2_)
    bg = pd.read_csv(RES / "census_inflamed_background.tsv", sep="\t", keep_default_na=False)
    # background in the sample group (dataset x disease) of the single highest diseased pseudobulk
    tb = bg[(bg.dataset_id == top.dataset_id) & (bg.disease == top.disease)]
    if len(tb) != 1:
        raise RuntimeError(f"no background row for the highest diseased pseudobulk ({top.dataset_id}, {top.disease})")
    out["inflamed_cell_max_bg_monomac_median"] = f(float(tb.monomac_RASGEF1C_median.iloc[0]))
    out["inflamed_cell_max_bg_control_median"] = (f(float(tb.control_RASGEF1C_median.iloc[0]))
                                                  if tb.control_RASGEF1C_median.iloc[0] != "" else None)
    for susp in ["cell", "nucleus"]:
        mg = inf[(inf.suspension == susp) & (inf.side == "microglia") & (inf.disease == "normal")].RASGEF1C_median.iloc[0]
        d = inf[(inf.suspension == susp) & (inf.side == "peripheral") & (inf.disease != "normal")]
        d = d.sort_values(["RASGEF1C_median", "disease"], ascending=[False, True])
        top = d.iloc[0]
        k = f"K2_{susp}"
        out[f"{k}_n_disease_groups"] = int(len(d))
        out[f"{k}_top_disease"] = top.disease
        out[f"{k}_top_median"] = f(top.RASGEF1C_median)
        out[f"{k}_top_n_pseudobulks"] = f(top.n_pseudobulks)
        out[f"{k}_top_n_datasets"] = f(top.n_datasets)
        out[f"{k}_top_pct_of_microglia"] = 100 * f(top.RASGEF1C_median) / f(mg)
        out[f"{k}_top_ratio"] = f((mg + PSEUDO) / (top.RASGEF1C_median + PSEUDO))
        over = d[d.RASGEF1C_median >= mg / 3]
        out[f"{k}_n_groups_over_third"] = int(len(over))
        out[f"{k}_groups_over_third"] = "; ".join(over.disease)
        if susp == "cell":
            # background check for the highest disease group (and every group over a third)
            for tag, dis in [("top", [top.disease]), ("over_third", list(over.disease))]:
                b = bg[bg.disease.isin(dis) & (bg.n_control > 0)]
                if b.empty:
                    continue
                out[f"K2_cell_{tag}_bg_n_dataset_groups"] = int(len(b))
                out[f"K2_cell_{tag}_bg_monomac_median_min"] = f(b.monomac_RASGEF1C_median.min())
                out[f"K2_cell_{tag}_bg_monomac_median_max"] = f(b.monomac_RASGEF1C_median.max())
                out[f"K2_cell_{tag}_bg_control_median_min"] = f(pd.to_numeric(b.control_RASGEF1C_median).min())
                out[f"K2_cell_{tag}_bg_control_median_max"] = f(pd.to_numeric(b.control_RASGEF1C_median).max())
            nb = bg[(bg.disease == "normal") & (bg.n_control > 0)]
            out["K2_cell_normal_control_median_median"] = f(pd.to_numeric(nb.control_RASGEF1C_median).median())
    for susp in ["cell", "nucleus"]:
        md = inf[(inf.suspension == susp) & (inf.side == "microglia") & (inf.disease != "normal")]
        out[f"microglia_disease_{susp}_n_groups"] = int(len(md))
    insel = pb[(pb.suspension_type == "nucleus") & (pb.tissue_type == "tissue") & (pb.side == "peripheral")
               & pb.group.isin(MONO_MAC) & (pb.disease != "normal")]
    out["inflamed_nucleus_n_pseudobulks"] = int(len(insel))
    out["inflamed_nucleus_pseudobulk_max"] = f(insel.RASGEF1C.max()) if len(insel) else None
    # within-dataset pairs
    if len(wd):
        out["within_n_pairs"] = int(len(wd))
        out["within_n_datasets"] = int(wd.dataset_id.nunique())
        out["within_ratio_min"] = f(wd.ratio.min())
        out["within_ratio_median"] = f(wd.ratio.median())
        out["within_ratio_max"] = f(wd.ratio.max())
        out["within_n_pairs_largest_dataset"] = int(wd.dataset_id.value_counts().max())
        out["within_n_pairs_below_3"] = int((wd.ratio < 3).sum())
    # microglia by tissue type
    for _, q in cul.iterrows():
        k = f"culture_{q.suspension_type}_{q.tissue_type.replace(' ', '_')}_{q.cell_type.replace(' ', '_')}"
        out[f"{k}_RASGEF1C_median"] = f(q.RASGEF1C_median)
        out[f"{k}_n_pseudobulks"] = f(q.n_pseudobulks)
        out[f"{k}_n_cells"] = f(q.n_cells)
    # CNS border macrophages and myeloid cells sampled from CNS tissue (comparison only)
    cb = pd.read_csv(RES / "census_cns_border.tsv", sep="\t")
    for _, q in cb.iterrows():
        tag = {"border macrophage": "border", "generic CNS macrophage label": "generic",
               "monocyte or macrophage in CNS tissue": "monomac",
               "monocyte or macrophage in cerebrospinal fluid": "csf"}[q.kind]
        k = f"cns_{q.condition}_{q.suspension_type}_{tag}"
        out[f"{k}_RASGEF1C_median"] = f(q.RASGEF1C_median)
        out[f"{k}_n_pseudobulks"] = f(q.n_pseudobulks)
        out[f"{k}_n_datasets"] = f(q.n_datasets)
        mg = r[(r.comparison == "all peripheral myeloid") & (r.suspension == q.suspension_type)
               & (r.gene == "RASGEF1C")].microglia_median.iloc[0]
        out[f"{k}_microglia_over"] = f((mg + PSEUDO) / (q.RASGEF1C_median + PSEUDO))
    # monocytes and macrophages sampled from diseased brain tissue (single cells): glioblastoma against other diseases
    cnsd = pb[(pb.suspension_type == "cell") & (pb.tissue_type == "tissue") & (pb.disease != "normal")
              & pb.tissue_general.isin(["brain", "spinal cord", "central nervous system"]) & pb.group.isin(MONO_MAC)]
    gbm, oth = cnsd[cnsd.disease == "glioblastoma"], cnsd[cnsd.disease != "glioblastoma"]
    healthy_pm = pb[(pb.suspension_type == "cell") & (pb.tissue_type == "tissue") & (pb.disease == "normal")
                    & (pb.side == "peripheral") & pb.group.isin(MONO_MAC)]
    out["brain_gbm_cell_monomac_n"] = int(len(gbm))
    out["brain_gbm_cell_monomac_n_datasets"] = int(gbm.dataset_id.nunique())
    out["brain_gbm_cell_monomac_RASGEF1C_min"] = f(gbm.RASGEF1C.min())
    out["brain_gbm_cell_monomac_RASGEF1C_max"] = f(gbm.RASGEF1C.max())
    out["brain_gbm_cell_monomac_P2RY12_median"] = f(gbm.P2RY12.median())
    out["brain_gbm_cell_monomac_TMEM119_median"] = f(gbm.TMEM119.median())
    out["brain_other_cell_monomac_n"] = int(len(oth))
    out["brain_other_cell_monomac_diseases"] = "; ".join(sorted(oth.disease.unique()))
    out["brain_other_cell_monomac_RASGEF1C_max"] = f(oth.RASGEF1C.max())
    out["healthy_peripheral_cell_monomac_P2RY12_median"] = f(healthy_pm.P2RY12.median())
    out["healthy_peripheral_cell_monomac_TMEM119_median"] = f(healthy_pm.TMEM119.median())
    # monocytes and macrophages sampled from normal CNS tissue (single cells), split by whether their P2RY12 reaches the
    # median of single-cell microglia (microglia-like) or not
    cnsn = pb[(pb.suspension_type == "cell") & (pb.tissue_type == "tissue") & (pb.disease == "normal")
              & pb.tissue_general.isin(["brain", "spinal cord", "central nervous system"]) & pb.group.isin(MONO_MAC)]
    mg_p2 = r[(r.comparison == "all peripheral myeloid") & (r.suspension == "cell")
              & (r.gene == "P2RY12")].microglia_median.iloc[0]
    out["microglia_cell_P2RY12_median"] = f(mg_p2)
    for tag, q in [("mglike", cnsn[cnsn.P2RY12 >= mg_p2]), ("other", cnsn[cnsn.P2RY12 < mg_p2])]:
        k = f"brain_normal_cell_monomac_{tag}"
        out[f"{k}_n"] = int(len(q))
        out[f"{k}_n_datasets"] = int(q.dataset_id.nunique())
        out[f"{k}_RASGEF1C_min"] = f(q.RASGEF1C.min()) if len(q) else None
        out[f"{k}_RASGEF1C_max"] = f(q.RASGEF1C.max()) if len(q) else None
        out[f"{k}_P2RY12_min"] = f(q.P2RY12.min()) if len(q) else None
        out[f"{k}_P2RY12_max"] = f(q.P2RY12.max()) if len(q) else None
    # where the microglia of the matched comparison come from (normal tissue): eye (mostly retina) against brain, spinal
    # cord, and central nervous system, with the ratio recomputed from the brain and spinal cord pseudobulks alone
    nmg = pb[(pb.disease == "normal") & (pb.tissue_type == "tissue") & (pb.side == "microglia")]
    for susp in ["cell", "nucleus"]:
        q = nmg[nmg.suspension_type == susp]
        cns = q[q.tissue_general.isin(["brain", "spinal cord", "central nervous system"])]
        worst = r[(r.comparison == "all peripheral myeloid") & (r.suspension == susp)
                  & (r.gene == "RASGEF1C")].worst_median.iloc[0]
        out[f"microglia_{susp}_n_eye"] = int((q.tissue_general == "eye").sum())
        out[f"microglia_{susp}_n_cns"] = int(len(cns))
        out[f"microglia_{susp}_cns_RASGEF1C_median"] = f(cns.RASGEF1C.median())
        out[f"microglia_{susp}_cns_ratio"] = f((cns.RASGEF1C.median() + PSEUDO) / (worst + PSEUDO))
    # tissue of the microglia and of their peripheral partners in the datasets that hold both
    if len(wd):
        keys = wd[["dataset_id", "suspension"]].drop_duplicates().itertuples(index=False)
        mg_eye = [(nmg[(nmg.dataset_id == d) & (nmg.suspension_type == s)].tissue_general == "eye").any()
                  for d, s in keys]
        out["within_n_datasets_with_eye_microglia"] = int(sum(mg_eye))
        out["within_n_datasets_eye_partners_only"] = int(
            wd.groupby(["dataset_id", "suspension"]).other_tissue.apply(lambda t: (t == "eye").all()).sum())
    out["n_pseudobulks_total"] = int(len(pb))
    out["n_datasets_total"] = int(pb.dataset_id.nunique())
    out["n_cells_total"] = int(pb.n_cells.sum())
    return out


def bulk():
    c = pd.read_csv(RES / "bulk_cohorts.tsv", sep="\t").set_index("cohort")
    out = {}
    for co, q in c.iterrows():
        out[f"{co}_n"] = f(q.n_samples)
        for k in ["per1e9bases", "perMjunc", "per1000HK"]:
            out[f"{co}_{k}_mean"] = f(q[f"RASGEF1C_{k}_mean"])
        for g in ["TREM2", "CD33"]:
            out[f"{co}_{g}_perMjunc_mean"] = f(q[f"{g}_perMjunc_mean"])
    fresh = c[c["class"] == "fresh microglia"]
    per = c[c["class"].isin(["peripheral resting", "peripheral stimulated"])]
    stim = c[c["class"] == "peripheral stimulated"]
    for k in ["per1e9bases", "perMjunc", "per1000HK"]:
        col = f"RASGEF1C_{k}_mean"
        pmax = per[col].max()
        out[f"fresh_over_periph_max_{k}_min"] = f(fresh[col].min() / pmax)
        out[f"fresh_over_periph_max_{k}_max"] = f(fresh[col].max() / pmax)
        out[f"periph_max_{k}_cohort"] = per[col].idxmax()
        out[f"fresh_over_stim_max_{k}_min"] = f(fresh[col].min() / stim[col].max())
        out[f"fresh_over_stim_max_{k}_max"] = f(fresh[col].max() / stim[col].max())
    col = "RASGEF1C_per1e9bases_mean"
    out["fresh_per1e9_min"] = f(fresh[col].min())
    out["fresh_per1e9_max"] = f(fresh[col].max())
    out["periph_per1e9_max"] = f(per[col].max())
    other = per[~per.index.str.startswith("mac_douvaras")]
    out["periph_other_studies_per1e9_max"] = f(other[col].max())
    out["n_fresh_samples"] = f(fresh.n_samples.sum())
    out["n_cohorts"] = int(len(c))
    out["n_studies"] = int(c.study.nunique())
    out["n_samples"] = f(c.n_samples.sum())
    out["n_periph_samples"] = f(per.n_samples.sum())
    out["n_periph_cohorts"] = int(len(per))
    out["n_stim_samples"] = f(stim.n_samples.sum())
    # the matched within-study comparison (Douvaras et al.): cultured fetal microglia against blood and liver macrophages
    fet = c.loc["mg_douvaras_fetal", col]
    for co in ["mac_douvaras_m0", "mac_douvaras_ifng_lps", "mac_douvaras_hepatic"]:
        out[f"matched_fetal_over_{co}"] = f(fet / c.loc[co, col])
    m = [c.loc[co, col] for co in ["mac_douvaras_m0", "mac_douvaras_ifng_lps", "mac_douvaras_hepatic"]]
    out["matched_fetal_over_mac_min"] = f(fet / max(m))
    out["matched_fetal_over_mac_max"] = f(fet / min(m))
    out["fresh_over_cultured_fetal_min"] = f(fresh[col].min() / fet)
    mcq = c.loc["mg_mcquade_ipsc", col]
    out["mcquade_over_fresh_min"] = f(mcq / fresh[col].max())
    out["mcquade_over_fresh_max"] = f(mcq / fresh[col].min())
    # sub-cohorts pooled in the definitions above, from the per-sample table: control and multiple sclerosis donors in
    # van der Poel et al., untreated and TGF-beta1 or IDE-1 treated McQuade microglia, and detection in the Ormel samples
    s = pd.read_csv(RES / "bulk_samples.tsv", sep="\t")
    sc = "RASGEF1C_per1e9bases"
    vdp = s[s.cohort == "mg_vanderpoel"]
    con = vdp.sample_title.str.startswith("Sample_CON_")
    out["vanderpoel_n_control"] = int(con.sum())
    out["vanderpoel_n_ms"] = int(vdp.sample_title.str.startswith("Sample_MS_").sum())
    out["vanderpoel_control_per1e9"] = f(vdp[con][sc].mean())
    out["vanderpoel_ms_per1e9"] = f(vdp[~con][sc].mean())
    fresh_con = fresh[col].copy()
    fresh_con["mg_vanderpoel"] = vdp[con][sc].mean()
    out["fresh_control_only_over_periph_max_min"] = f(fresh_con.min() / per[col].max())
    out["fresh_control_only_per1e9_min"] = f(fresh_con.min())
    mq = s[s.cohort == "mg_mcquade_ipsc"]
    treated = mq.sample_title.str.contains("TGFB1|IDE-1")
    out["mcquade_n_treated"] = int(treated.sum())
    out["mcquade_untreated_over_fresh_min"] = f(mq[~treated][sc].mean() / fresh[col].max())
    out["mcquade_untreated_over_fresh_max"] = f(mq[~treated][sc].mean() / fresh[col].min())
    orm = s[s.study_acc == "SRP114975"]
    myel = ["RASGEF1C", "TREM2", "CD33", "P2RY12", "CX3CR1"]
    org = orm[orm.cohort == "mg_ormel_organoid"]
    out["ormel_n_samples"] = int(len(orm))
    out["ormel_n_with_p2ry12_or_cx3cr1"] = int(((orm.P2RY12 > 0) | (orm.CX3CR1 > 0)).sum())
    out["organoid_n_no_myeloid_reads"] = int((org[myel].sum(axis=1) == 0).sum())
    out["organoid_n_with_trem2"] = int((org.TREM2 > 0).sum())
    out["organoid_with_trem2_rasgef1c_reads"] = int(org[org.TREM2 > 0].RASGEF1C.sum())
    out["ormel_primary_n_zero_rasgef1c"] = int((orm[orm.cohort == "mg_ormel_primary"].RASGEF1C == 0).sum())
    return out


def genetics():
    gw = pd.read_csv(RES / "gwas_rs113706587.tsv", sep="\t")
    b = gw[gw.first_author == "Bellenguez C"].iloc[0]
    gt = pd.read_csv(RES / "gtex_rs113706587.tsv", sep="\t")
    g = gt[gt.gene == "RASGEF1C"]
    eq = pd.read_csv(RES / "microglia_eqtl_RASGEF1C.tsv", sep="\t")
    hit = eq[eq.SNP == "rs113706587"].iloc[0]
    return {
        "gwas_bellenguez_or": f(b.odds_ratio), "gwas_bellenguez_p": f(b.p_value), "gwas_bellenguez_ci": b.ci,
        "gwas_bellenguez_risk_freq": float(b.risk_frequency),
        "gwas_bellenguez_ci_low": float(b.ci.strip("[]").split("-")[0]),
        "gwas_bellenguez_ci_high": float(b.ci.strip("[]").split("-")[1]), "gwas_n_studies": int(gw.pubmed_id.nunique()),
        "gtex_n_tissues": int(len(g)), "gtex_nes_min": f(g.nes_alt_A.min()), "gtex_nes_max": f(g.nes_alt_A.max()),
        "gtex_n_negative": int((g.nes_alt_A < 0).sum()),
        "gtex_caudate_nes": f(g.set_index("tissue").loc["Brain_Caudate_basal_ganglia", "nes_alt_A"]),
        "gtex_caudate_p": f(g.set_index("tissue").loc["Brain_Caudate_basal_ganglia", "p_value"]),
        "gtex_p_max": f(g.p_value.max()),
        "eqtl_beta_A": f(hit.beta_alt_A), "eqtl_beta_G": f(hit.beta), "eqtl_p": f(hit["p.value"]),
        "eqtl_rank": f(hit["rank"]), "eqtl_n_variants": int(len(eq)), "eqtl_lead_p": f(eq["p.value"].min()),
        "eqtl_maf": f(hit.maf),
    }


def main():
    out = {"hpa": hpa(), "census": census(), "bulk": bulk(), "genetics": genetics()}
    with open(HERE / "numbers.json", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
