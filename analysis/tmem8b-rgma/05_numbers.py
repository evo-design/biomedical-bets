"""Collect every number shown on the TMEM8B-RGMA page into numbers.json (values as computed; the page rounds them).

Reads results/ only (04_tables.py, 02_opentargets.py, 03_catalog.py)."""
import json
import sys

import numpy as np
import pandas as pd
from scipy.special import ndtri_exp

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis/tmem8b-rgma"
RES = A / "results"


def tsv(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


def row(df, **cond):
    m = np.ones(len(df), bool)
    for k, v in cond.items():
        m &= (df[k] == v).to_numpy()
    if m.sum() != 1:
        raise SystemExit(f"expected one row for {cond}, found {m.sum()}")
    return df[m].iloc[0]


def assay(r):
    lo, hi = r.beta - 1.96 * r.se, r.beta + 1.96 * r.se
    return dict(beta=r.beta, se=r.se, z=r.z, p=r.p, log10p=r.log10p, ci95=[lo, hi], allele_freq=r.allele_freq,
                n=int(r.n))


def main():
    N = {}
    rows = tsv("assay_rows.tsv")
    for src in ["loya", "csf"]:
        for prot in ["RGMA", "RGMB", "HJV"]:
            for var in ["rs1885372", "rs10738948", "15:93066542", "rs12740374", "1:109275908"]:
                N[f"{src}_{prot}_{var}"] = assay(row(rows, source=src, protein=prot, variant=var))
    N["loya_HJV_expected_z_if_like_RGMA"] = N["loya_RGMA_rs1885372"]["z"]
    # African-ancestry plasma SomaScan RGMA (Yang et al. 2025), at the two leads
    for var in ["rs1885372", "rs10738948"]:
        N[f"afr_RGMA_{var}"] = assay(row(rows, source="afr", protein="RGMA", variant=var))

    cnt = tsv("ot_ukbppp_count.tsv").iloc[0]
    loc = tsv("locus_pqtl.tsv")
    cs = tsv("ot_sets.tsv")
    rg = cs[cs.contains_lead & (cs.studyType == "pqtl") & (cs.projectId == "UKB_PPP_EUR")]   # genome-wide
    N["ukbppp"] = dict(pqtl_studies=int(cnt.ukbppp_pqtl_studies), proteins=int(cnt.ukbppp_proteins),
                       sets_led_in_window=len(loc), proteins_led_in_window=sorted(loc.gene.dropna().unique().tolist()),
                       sets_containing_lead=len(rg), proteins_containing_lead=sorted(rg.gene.unique().tolist()))
    r = row(loc, gene="RGMA", contains_lead=True)
    N["ukbppp_RGMA_set"] = dict(lead=r.leadVariantId, log10p=r.top_log10p, beta=r.lead_beta, pip=r.pip_rs1885372)
    # The Open Targets beta is a SuSiE-inf fine-mapped value and the Loya betas are not in SD units, so both marginal
    # associations are put on one scale: SD units per allele from z, t / sqrt(2f(1-f) (t^2 + N - 2)), with the UK Biobank
    # European allele frequency of rs1885372-G from the Loya file and z from the Open Targets lead -log10 P
    n_ot = int(cs[cs.contains_lead & (cs.projectId == "UKB_PPP_EUR")].nSamples.iloc[0])
    f = N["loya_RGMA_rs1885372"]["allele_freq"]
    z_ot = -float(ndtri_exp(-r.top_log10p * np.log(10) - np.log(2))) * np.sign(r.lead_beta)
    sd_units = lambda t, n: t / np.sqrt(2 * f * (1 - f) * (t * t + n - 2))  # noqa: E731
    lo = N["loya_RGMA_rs1885372"]
    N["ukbppp_RGMA_set"].update(n_samples=n_ot, z_from_log10p=z_ot, beta_sd_from_z=sd_units(z_ot, n_ot),
                                loya_beta_sd_from_z=sd_units(lo["z"], lo["n"]),
                                loya_implied_phenotype_sd=lo["se"] * np.sqrt(2 * f * (1 - f) * lo["n"]))
    N["ukbppp_RGMA_window_sets"] = loc[loc.gene == "RGMA"][["leadVariantId", "top_log10p", "lead_beta"]].to_dict("records")

    q = tsv("qtl_direction.tsv")
    t = q[(q.gene == "TMEM8B") & (q.studyType == "eqtl")]
    g = t[t.gene_level]
    N["tmem8b_eqtl"] = dict(
        gene_level_sets=len(g), gene_level_lower=int(g.lower_with_rgma_lowering_allele.sum()),
        gene_level_projects=int(g.projectId.nunique()), gene_level_biosamples=int(g.biosampleId.nunique()),
        gene_level_beta_range=[g.beta_lead.min(), g.beta_lead.max()],
        gene_level_by_project=g.projectId.value_counts().to_dict(),
        gene_level_lower_by_project=g.groupby("projectId").lower_with_rgma_lowering_allele.sum().to_dict(),
        gene_level_lead_used=g.lead_used.value_counts().to_dict(),
        exon_sets=int((t.level == "exon").sum()), exon_lower=int(t[t.level == "exon"].lower_with_rgma_lowering_allele.sum()),
        tx_sets=int((t.level == "tx").sum()), tx_lower=int(t[t.level == "tx"].lower_with_rgma_lowering_allele.sum()))
    N["tmem8b_other_qtl_sets"] = q[(q.gene == "TMEM8B") & (q.studyType != "eqtl")].studyType.value_counts().to_dict()
    # single-cell gene-expression sets are kept apart from the bulk gene-level count above
    sc = q[(q.gene == "TMEM8B") & (q.studyType == "sceqtl")]
    N["tmem8b_sceqtl"] = dict(
        sets=len(sc), lower=int(sc.lower_with_rgma_lowering_allele.sum()),
        higher=int((~sc.lower_with_rgma_lowering_allele).sum()),
        higher_studies=sorted(sc[~sc.lower_with_rgma_lowering_allele].studyId.tolist()),
        higher_projects=sorted(sc[~sc.lower_with_rgma_lowering_allele].projectId.unique().tolist()),
        higher_beta_range=[sc[~sc.lower_with_rgma_lowering_allele].beta_lead.min(),
                           sc[~sc.lower_with_rgma_lowering_allele].beta_lead.max()])
    oth = q[(q.gene != "TMEM8B") & q.gene_level]
    N["other_gene_level_eqtl"] = oth.groupby("gene").size().to_dict()

    coh = tsv("cohorts.tsv")
    N["cohorts"] = coh.to_dict("records")

    hj = tsv("assay_check.tsv")
    N["assay_check"] = hj.to_dict("records")

    gw = tsv("gwas_at_lead.tsv")
    N["gwas_at_lead"] = gw[["traitFromSource", "publicationFirstAuthor", "leadVariantId", "top_log10p", "lead_used",
                            "beta_lead", "log10p_lead"]].to_dict("records")

    af = tsv("coloc_af.tsv")
    rg_af = af[af.right_gene == "RGMA"]
    N["af_coloc_RGMA"] = rg_af[["left_studyId", "left_publicationFirstAuthor", "h4", "betaRatioSignAverage"]].to_dict(
        "records")
    strong = af[af.h4 >= 0.8]
    N["af_coloc_genes_h4_08"] = strong.groupby("right_gene").rightLocusId.nunique().sort_values(
        ascending=False).to_dict()
    N["af_coloc_NPR2_h4_max"] = strong[strong.right_gene == "NPR2"].h4.max()
    # the TMEM8B sets colocalizing at H4 >= 0.8 with either atrial fibrillation set, by QTL type and direction
    # (betaRatioSignAverage -1: effects in opposite directions, as for RGMA)
    tm = strong[strong.right_gene == "TMEM8B"].groupby(["rightLocusId", "right_studyType", "right_studyId"]) \
        .betaRatioSignAverage.agg(["min", "max"]).reset_index()
    assert (tm["min"] == tm["max"]).all()
    gl = tm[(tm.right_studyType == "eqtl") & tm.right_studyId.str.contains("_ge_|_microarray_")]
    sct = tm[tm.right_studyType == "sceqtl"]
    N["af_coloc_TMEM8B"] = dict(
        sets=len(tm), by_type=tm.right_studyType.value_counts().to_dict(),
        bulk_gene_level=len(gl), bulk_gene_level_opposite=int((gl["min"] < 0).sum()),
        sceqtl=len(sct), sceqtl_same_direction=int((sct["min"] > 0).sum()),
        sceqtl_projects=sorted(q[q.id.isin(sct.rightLocusId)].projectId.unique().tolist()),
        by_af_study=strong[strong.right_gene == "TMEM8B"].groupby("left_publicationFirstAuthor").rightLocusId.nunique().to_dict())

    cat = tsv("catalog_rgm_rows.tsv")
    N["catalog_rows"] = cat[["protein", "FIRST AUTHOR", "STUDY ACCESSION", "INITIAL SAMPLE SIZE", "lead_rsid",
                             "P-VALUE", "PVALUE_MLOG", "OR or BETA", "95% CI (TEXT)", "r2_rs1885372_GBR"]].to_dict(
        "records")

    # P values shown in scientific notation (10^-log10 P; only where above the floating-point floor)
    P = {}
    for r in N["cohorts"]:
        if r["log10p"] < 300:
            P[f"cohort {r['cohort']}"] = 10 ** -r["log10p"]
    for r in N["assay_check"]:
        if r["log10p"] == r["log10p"] and r["log10p"] < 300:
            P[f"{r['protein']} {r['platform']} {r['locus']}"] = 10 ** -r["log10p"]
    for r in N["gwas_at_lead"]:
        if r["log10p_lead"] is not None and r["log10p_lead"] == r["log10p_lead"] and r["log10p_lead"] < 300:
            P[f"{r['traitFromSource']} ({r['publicationFirstAuthor']}, {r['leadVariantId']})"] = 10 ** -r["log10p_lead"]
    N["p_values"] = P

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, list):
            return [clean(v) for v in o]
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating, float)):
            return None if np.isnan(o) else float(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o

    json.dump(clean(N), open(A / "numbers.json", "w"), indent=1, sort_keys=False)
    print(json.dumps(clean({k: N[k] for k in ["ukbppp", "ukbppp_RGMA_set", "tmem8b_eqtl", "af_coloc_genes_h4_08"]}),
                     indent=1))


if __name__ == "__main__":
    main()
