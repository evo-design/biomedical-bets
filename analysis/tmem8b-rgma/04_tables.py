"""Tables behind every number and figure of the TMEM8B-RGMA page.

Inputs: the rows read at the locus (dl/loya_scan, dl/csf_scan, dl/afr_scan; fetch_data.sh scan), results/scan_set_*.tsv,
results/ot_sets.tsv, ot_coloc.tsv, ot_ukbppp_count.tsv (02_opentargets.py), and results/catalog_rgm_rows.tsv
(03_catalog.py). Every beta is aligned to the allele named in ALLELE: the RGMA-lowering alleles rs1885372-G and
rs10738948-C (Open Targets reports betas for these same alternative alleles), the A>G allele G at chr15:93,066,542, and
the alternative alleles T at the two SORT1-locus variants. -log10 P is taken from the file, or computed from z = beta/SE
where the file's P is at the floating-point floor.
Outputs (results/)
  assay_rows.tsv        plasma Olink (UK Biobank) and cerebrospinal fluid SomaScan rows for RGMA, RGMB, and HJV, and
                        African-ancestry plasma SomaScan rows for RGMA (Yang et al. 2025)
  locus_pqtl.tsv        every UK Biobank (UKB-PPP) pQTL credible set led within 250 kb of rs1885372
  qtl_direction.tsv     every molecular QTL credible set that contains a lead variant, with its beta at the lead
  cohorts.tsv           the plasma and cerebrospinal fluid RGMA association at the locus in each cohort
  assay_check.tsv       HJV and RGMA on each platform and fluid at the TMEM8B locus, the RGMA locus, and the SORT1
                        locus (signed log10 P)
  gwas_at_lead.tsv      every GWAS credible set that contains a lead variant
  coloc_af.tsv          colocalisation of the two atrial fibrillation credible sets with every molecular QTL"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/tmem8b-rgma"
DL = DATA / "tmem8b-rgma/dl"
RES = A / "results"
ALLELE = {(9, 35838033): ("rs1885372", "G"), (9, 35833451): ("rs10738948", "C"), (15, 93066542): ("15:93066542", "G"),
          (1, 109274968): ("rs12740374", "T"), (1, 109275908): ("1:109275908", "T")}
LEADS = {"rs1885372": "9_35838033_A_G", "rs10738948": "9_35833451_T_C"}
LO, HI = 35_588_033, 36_088_033


def log10p_from_z(z):
    return -(norm.logsf(abs(z)) + np.log(2)) / np.log(10)


def log10p(p, z):
    """-log10 P from the file, or from z where the file's P is at the floating-point floor (5e-324)."""
    return -np.log10(p) if p > 1e-300 else log10p_from_z(z)


def r2_gbr(rsid):
    if rsid == "rs1885372":
        return 1.0
    d = json.load(open(DL / f"ensembl/ld_rs1885372_{rsid}_GBR.json"))
    return float(d[0]["r2"]) if d else np.nan


def read_scan(kind):
    sets = pd.read_csv(RES / f"scan_set_{kind}.tsv", sep="\t", dtype=str)
    out = []
    for _, s in sets.iterrows():
        f = DL / f"{kind}_scan/{s.accession}.tsv"
        if not f.exists():
            raise SystemExit(f"missing {f}; run fetch_data.sh scan")
        d = pd.read_csv(f, sep="\t", dtype=str)
        if d.empty:
            raise SystemExit(f"no rows in {f}")
        for _, r in d.iterrows():
            key = (int(r.chromosome), int(r.base_pair_location))
            if key not in ALLELE:
                raise SystemExit(f"unexpected position {key} in {f}")
            name, allele = ALLELE[key]
            if r.effect_allele == allele:
                sign = 1.0
            elif r.other_allele == allele:
                sign = -1.0
            else:
                raise SystemExit(f"{f}: alleles {r.effect_allele}/{r.other_allele} do not include {allele}")
            beta, se = sign * float(r.beta), float(r.standard_error)
            eaf = float(r.effect_allele_frequency) if sign > 0 else 1 - float(r.effect_allele_frequency)
            out.append(dict(source=kind, accession=s.accession, protein=s.protein, variant=name, allele=allele,
                            chrom=key[0], pos=key[1], beta=beta, se=se, z=beta / se, p=float(r.p_value),
                            log10p=log10p(float(r.p_value), beta / se), allele_freq=eaf, n=int(float(r.n)) if "n" in r else np.nan))
    return pd.DataFrame(out)


def main():
    rows = pd.concat([read_scan("loya"), read_scan("csf"), read_scan("afr")], ignore_index=True)
    rows.to_csv(RES / "assay_rows.tsv", sep="\t", index=False)

    cs = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
    cs["lead_pos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
    cs["lead_chrom"] = cs.leadVariantId.str.split("_").str[0]
    for c in ["beta", "log10p", "pip"]:
        cs[f"{c}_lead"] = cs[f"{c}_rs1885372"].fillna(cs[f"{c}_rs10738948"])
    cs["lead_used"] = np.where(cs.beta_rs1885372.notna(), "rs1885372",
                               np.where(cs.beta_rs10738948.notna(), "rs10738948", ""))

    # UKB-PPP pQTL credible sets led in the window
    loc = cs[(cs.projectId == "UKB_PPP_EUR") & (cs.studyType == "pqtl") & (cs.lead_chrom == "9") &
             cs.lead_pos.between(LO, HI)].copy()
    loc = loc[["gene", "studyId", "id", "leadVariantId", "lead_pos", "top_log10p", "lead_beta", "contains_lead",
               "pip_rs1885372", "pip_rs10738948"]].sort_values(["lead_pos", "gene"])
    loc.to_csv(RES / "locus_pqtl.tsv", sep="\t", index=False)

    # molecular QTL sets that contain a lead
    q = cs[cs.contains_lead & cs.studyType.isin(["eqtl", "sqtl", "tuqtl", "sceqtl", "scsqtl", "sctuqtl"])].copy()
    q["level"] = q.studyId.str.extract(r"_(ge|microarray|exon|tx|txrev|leafcutter|majiq)_")[0].fillna(q.studyType)
    q.loc[q.studyType != "eqtl", "level"] = q.studyType
    q["gene_level"] = q.level.isin(["ge", "microarray"])
    q["lower_with_rgma_lowering_allele"] = q.beta_lead < 0
    q = q[["gene", "studyType", "level", "gene_level", "projectId", "biosampleId", "studyId", "id", "leadVariantId",
           "lead_used", "beta_lead", "log10p_lead", "pip_lead", "lower_with_rgma_lowering_allele"]]
    q = q.sort_values(["gene", "studyType", "level", "projectId", "studyId", "id"])
    q.to_csv(RES / "qtl_direction.tsv", sep="\t", index=False)

    # RGMA by cohort
    cat = pd.read_csv(RES / "catalog_rgm_rows.tsv", sep="\t", dtype={"PUBMEDID": str})
    coh = []
    r = rows[(rows.source == "loya") & (rows.protein == "RGMA") & (rows.variant == "rs1885372")].iloc[0]
    coh.append(dict(cohort="UK Biobank", platform="Olink", fluid="plasma", n=int(r.n), variant="rs1885372",
                    r2_rs1885372_GBR=1.0, beta=r.beta, log10p=r.log10p, source="Loya et al. 2025 summary statistics"))
    f = cs[cs.publicationFirstAuthor.fillna("").str.startswith("Pietzner") &
           cs.traitFromSource.str.contains("Repulsive guidance molecule A") & cs.contains_lead].iloc[0]
    coh.append(dict(cohort="Fenland", platform="SomaScan", fluid="plasma", n=int(f.nSamples), variant=f.lead_used,
                    r2_rs1885372_GBR=r2_gbr(f.lead_used), beta=f.beta_lead, log10p=f.log10p_lead,
                    source="Pietzner et al. 2021, Open Targets credible set"))
    for author, cohort, platform in [("Gudjonsson A", "AGES-Reykjavik", "SomaScan"), ("Sun BB", "INTERVAL", "SomaScan"),
                                     ("Png G", "MANOLIS and Pomak", "Olink")]:
        c = cat[(cat.protein == "RGMA") & (cat["FIRST AUTHOR"] == author)]
        if len(c) != 1:
            raise SystemExit(f"expected one RGMA catalog row for {author}, found {len(c)}")
        c = c.iloc[0]
        coh.append(dict(cohort=cohort, platform=platform, fluid="serum" if author in ("Gudjonsson A", "Png G") else "plasma",
                        n=int(str(c["INITIAL SAMPLE SIZE"]).split()[0].replace(",", "")), variant=c.lead_rsid,
                        r2_rs1885372_GBR=c.r2_rs1885372_GBR, beta=np.nan, log10p=float(c.PVALUE_MLOG),
                        source=f"{author} et al., GWAS Catalog {c['STUDY ACCESSION']}"))
    r = rows[(rows.source == "csf") & (rows.protein == "RGMA") & (rows.variant == "rs1885372")].iloc[0]
    coh.append(dict(cohort="Knight ADRC and others", platform="SomaScan", fluid="cerebrospinal fluid", n=r.n,
                    variant="rs1885372", r2_rs1885372_GBR=1.0, beta=r.beta, log10p=r.log10p,
                    source="Western et al. 2024 summary statistics"))
    coh = pd.DataFrame(coh)
    coh.to_csv(RES / "cohorts.tsv", sep="\t", index=False)

    # assay check: signed log10 P for HJV and RGMA on each platform and fluid at three loci
    hj = []
    loci = [("rs1885372", "TMEM8B (rs1885372-G)"), ("15:93066542", "RGMA (chr15:93,066,542-G)"),
            ("1:109275908", "SORT1 (chr1:109,275,908-T)")]
    for src, platform in [("loya", "Olink (UK Biobank)"), ("csf", "SomaScan cerebrospinal fluid (Western)")]:
        for prot in ["HJV", "RGMA"]:
            for var, label in loci:
                r = rows[(rows.source == src) & (rows.protein == prot) & (rows.variant == var)]
                if len(r) != 1:
                    raise SystemExit(f"no {src} {prot} row at {var}")
                r = r.iloc[0]
                hj.append(dict(protein=prot, platform=platform, locus=label, beta=r.beta, log10p=r.log10p,
                               signed_log10p=np.sign(r.beta) * r.log10p, in_credible_set=np.nan,
                               source="Loya et al. 2025" if src == "loya" else "Western et al. 2024"))
    vid = {"TMEM8B (rs1885372-G)": "9_35838033_A_G", "RGMA (chr15:93,066,542-G)": "15_93066542_A_G",
           "SORT1 (chr1:109,275,908-T)": "1_109275908_C_T"}
    v = pd.read_csv(RES / "ot_variants.tsv.gz", sep="\t")
    pz = cs[cs.publicationFirstAuthor.fillna("").str.startswith("Pietzner")]
    for prot, pat in [("HJV", "Hemojuvelin"), ("RGMA", "Repulsive guidance molecule A")]:
        ids = pz[pz.traitFromSource.str.contains(pat)].id
        sub = v[v.credibleSetId.isin(ids)]
        for label, vi in vid.items():
            s = sub[sub.variantId == vi]
            if prot == "RGMA" and label.startswith("TMEM8B") and s.empty:
                s = sub[sub.variantId == LEADS["rs10738948"]]   # Fenland RGMA set is led by rs10738948-C
            s = s.dropna(subset=["reportedBeta"])
            if s.empty:
                hj.append(dict(protein=prot, platform="SomaScan (Fenland)", locus=label, beta=np.nan, log10p=np.nan,
                               signed_log10p=np.nan, in_credible_set=False,
                               source="Pietzner et al. 2021: no credible set at this locus"))
                continue
            s = s.sort_values("log10p").iloc[-1]
            hj.append(dict(protein=prot, platform="SomaScan (Fenland)", locus=label, beta=s.reportedBeta,
                           log10p=s.log10p, signed_log10p=np.sign(s.reportedBeta) * s.log10p, in_credible_set=True,
                           source=f"Pietzner et al. 2021, Open Targets {s.variantId}"))
    pd.DataFrame(hj).to_csv(RES / "assay_check.tsv", sep="\t", index=False)

    # GWAS credible sets that contain a lead
    g = cs[cs.contains_lead & (cs.studyType == "gwas")]
    g = g[["traitFromSource", "publicationFirstAuthor", "studyId", "id", "leadVariantId", "top_log10p", "lead_used",
           "beta_lead", "log10p_lead", "pip_lead"]].sort_values("top_log10p", ascending=False)
    g.to_csv(RES / "gwas_at_lead.tsv", sep="\t", index=False)

    # colocalisation of the atrial fibrillation sets
    co = pd.read_csv(RES / "ot_coloc.tsv", sep="\t")
    af = co[co.left_traitFromSource.fillna("").str.lower().str.contains("atrial fibrillation")]
    af = af[["left_studyId", "left_traitFromSource", "left_publicationFirstAuthor", "leftLocusId", "right_studyType",
             "right_gene", "right_projectId", "right_studyId", "rightLocusId", "h3", "h4", "clpp",
             "betaRatioSignAverage", "numberColocalisingVariants"]].sort_values(["left_studyId", "right_gene",
                                                                                 "right_studyId", "rightLocusId"])
    af.to_csv(RES / "coloc_af.tsv", sep="\t", index=False)
    print(coh.to_string(index=False))
    print(pd.DataFrame(hj).to_string(index=False))


if __name__ == "__main__":
    main()
