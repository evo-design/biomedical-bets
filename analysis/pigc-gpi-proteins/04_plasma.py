"""Effects of the PIGC haplotype (rs1063412-A, Ser266) on plasma proteins, and the supporting tables.

Inputs: results/olink_panel.tsv and results/scan_set.tsv (01_sets.py), the UK Biobank Olink rows read by fetch_data.sh
scan (dl/loya_scan/<accession>.tsv; Loya et al. 2025, sample size from the n column), the alpha2delta rows read by
fetch_data.sh a2d (dl/a2d/; sample sizes from the GWAS Catalog studies file), the eQTLGen rows of rs1063412
(dl/eqtlgen/), and the Open Targets tables of 02_opentargets.py.

Allele: every effect is given for rs1063412-A, the allele that encodes serine 266 of PIGC (z = beta / SE).

Outputs
  results/plasma_scan.tsv      every protein of the read set with z, beta, SE, and P at rs1063412-A
  results/targets.tsv          the UK Biobank proteins whose Open Targets credible set contains rs1063412, and the
                               proteins named near PIGC in the GWAS Catalog, with their effects
  results/heldout_gpi.tsv      GPI-anchored proteins outside the targets and the named proteins
  results/a2d_rows.tsv         alpha2delta-1 (Niu et al. 2025) and alpha2delta-3 (AGES-Reykjavik) at rs1063412-A
  results/eqtl_rs1063412.tsv   eQTLGen whole-blood rows of rs1063412, z for the A allele
  results/ages_rs2269615.tsv   the AGES-Reykjavik alpha2delta-3 row of rs2269615 (the INTERVAL lead)
  results/ld_gbr.tsv           Ensembl LD (1000 Genomes GBR) of rs1063412 with the cataloged leads
  results/vep_rs1063412.tsv    Ensembl VEP missense consequence of rs1063412-A in PIGC
  results/tests.tsv            the tests below, one row each
Tests
  target_gpi: GPI-anchored share (UniProt lipidation or keyword) of the fine-mapped targets against the Olink panel
       (one-sided Fisher)
  heldout: |z| of GPI-anchored proteins outside the targets and the named proteins against the random proteins
       (200 drawn from those neither GPI-anchored nor graded by Lee et al. 2020, less any target or named protein),
       one-sided Mann-Whitney; also counts at P < 0.05 and at the Bonferroni threshold 0.05 / 2,923, with the two-sided
       P of z = beta / SE (p_z; the p_value column of the Loya et al. files comes from their calibrated mixed-model
       score test and is smaller than the P implied by beta / SE for most proteins, most of all for PSCA, so the counts
       use the statistic the page reports). The same counts with the listed p_value are kept as heldout_*_file.
  direction: sign of the targets at rs1063412-A
  pigc_eqtl: sign of rs1063412-A in the PIGC expression credible sets of Open Targets (studyType eqtl, which holds
       gene-, exon-, and transcript-level eQTL Catalogue sets); pigc_eqtl_ge: the gene-level sets alone"""
import json
import sys

import re

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, norm

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pigc-gpi-proteins"
DL = DATA / "pigc-gpi-proteins/dl"
RES = A / "results"
CHROM, POS, ALLELE = "1", 172441827, "A"
# proteins named near PIGC in the GWAS Catalog (Loya et al. rows within 500 kb; read-set role "named" in 01_sets.py)
NAMED = ["CD58", "CD14", "CNTN3", "ACHE", "NCAM1", "RTN4R", "BST2", "RGMA", "CTSE", "KEL", "CES3", "IDUA", "IL1RL2",
         "NAAA", "SMPD1", "TNFRSF4", "TP53BP1", "FASLG", "TNN"]
N_PANEL = 2923
BONF = 0.05 / N_PANEL
A2D = {"GCST90453244": ("CACNA2D1", "Niu et al. 2025, HOLBAEK"),
       "GCST90453655": ("CACNA2D1", "Niu et al. 2025, HOLBAEK"),
       "GCST90454030": ("CACNA2D1", "Niu et al. 2025, GALAXY"),
       "GCST90090359": ("CACNA2D3", "Gudjonsson et al. 2022, AGES-Reykjavik")}
STUDIES = DL / "gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"


def catalog_n(accessions):
    """Initial sample size of each study accession, from the GWAS Catalog studies file (one cohort per study)."""
    st = pd.read_csv(STUDIES, sep="\t", dtype=str, usecols=["STUDY ACCESSION", "INITIAL SAMPLE SIZE"])
    st = st[st["STUDY ACCESSION"].isin(accessions)].set_index("STUDY ACCESSION")["INITIAL SAMPLE SIZE"]
    out = {}
    for acc in accessions:
        nums = re.findall(r"\d[\d,]*", st.get(acc, ""))
        if len(nums) != 1:
            raise SystemExit(f"{acc}: expected one sample size in the studies file, found {st.get(acc)!r}")
        out[acc] = int(nums[0].replace(",", ""))
    return out


def row_at(f, label):
    if not f.exists() or f.stat().st_size == 0:
        raise SystemExit(f"missing rows for {label}: {f}")
    d = pd.read_csv(f, sep="\t", dtype=str)
    d.columns = [c.strip() for c in d.columns]
    r = d[(d.chromosome.str.strip() == CHROM) & (d.base_pair_location.astype(int) == POS)]
    r = r[(r.effect_allele == ALLELE) | (r.other_allele == ALLELE)]
    if len(r) != 1:
        raise SystemExit(f"{label}: expected one row at rs1063412, found {len(r)}")
    r = r.iloc[0]
    sign = 1.0 if r.effect_allele == ALLELE else -1.0
    beta, se = sign * float(r.beta), float(r.standard_error)
    eaf = float(r.effect_allele_frequency)
    out = dict(beta=beta, se=se, z=beta / se, p=float(r.p_value), p_z=float(2 * norm.sf(abs(beta / se))),
               af_A=eaf if sign > 0 else 1 - eaf)
    if "n" in r.index:
        out["n_file"] = int(float(r.n))
    return out


def mw(a, b):
    return mannwhitneyu(np.abs(a), np.abs(b), alternative="greater").pvalue


def main():
    panel = pd.read_csv(RES / "olink_panel.tsv", sep="\t", dtype={"lee_class": str, "role": str}).fillna(
        {"lee_class": "", "role": ""})
    if len(panel) != N_PANEL:
        raise SystemExit(f"panel has {len(panel)} proteins, expected {N_PANEL}")
    scan = pd.read_csv(RES / "scan_set.tsv", sep="\t")
    sel = panel[panel.accession.isin(scan.accession)].copy()
    rows = [dict(accession=a, **row_at(DL / f"loya_scan/{a}.tsv", a)) for a in sel.accession]
    df = sel.merge(pd.DataFrame(rows), on="accession").sort_values("accession").reset_index(drop=True)
    df.to_csv(RES / "plasma_scan.tsv", sep="\t", index=False)
    tests = []

    # fine-mapped targets: UK Biobank proteins whose Open Targets credible set contains rs1063412
    ot = pd.read_csv(RES / "ot_pqtl_sets.tsv", sep="\t")
    hit = ot[(ot.projectId == "UKB_PPP_EUR") & ot.contains_rs1063412]
    tgt = sorted(set(hit.protein))
    t = df[df.protein.isin(set(tgt) | set(NAMED))].copy()
    t["fine_mapped"] = t.protein.isin(tgt)
    t = t.merge(hit[["protein", "pip_rs1063412", "top_log10p", "leadVariantId"]], on="protein", how="left")
    t.sort_values(["fine_mapped", "z"], ascending=[False, True]).to_csv(RES / "targets.tsv", sep="\t", index=False)
    tp = panel[panel.protein.isin(tgt)]
    if len(tp) != len(tgt):
        raise SystemExit(f"targets missing from the panel: {set(tgt) - set(tp.protein)}")
    for col in ["gpi_any", "gpi"]:
        k, n = int(tp[col].sum()), len(tp)
        K, N = int(panel[col].sum()), len(panel)
        _, p = fisher_exact([[k, n - k], [K - k, N - K - (n - k)]], alternative="greater")
        tests.append(dict(test=f"target_{col}", n1=n, n2=k, median1=K, median2=N, p=p,
                          note=f"targets (n1), {col} among them (n2), panel {col} (median1) of panel (median2)"))
    tests.append(dict(test="direction", n1=len(tp), n2=int((t[t.fine_mapped].z > 0).sum()), median1=np.nan,
                      median2=np.nan, p=np.nan, note="targets; n raised by rs1063412-A"))

    # held-out GPI-anchored proteins against the random background
    held = df[df.gpi_any & ~df.protein.isin(set(tgt) | set(NAMED))]
    bg = df[df.background.astype(bool) & ~df.protein.isin(set(tgt) | set(NAMED))]   # CD58 was also drawn at random
    tests.append(dict(test="heldout", n1=len(held), n2=len(bg), median1=np.median(np.abs(held.z)),
                      median2=np.median(np.abs(bg.z)), p=mw(held.z, bg.z), note="held-out GPI |z| vs background |z|"))
    for name, thr in [("p05", 0.05), ("bonf", BONF)]:
        tests.append(dict(test=f"heldout_{name}", n1=int((held.p_z < thr).sum()), n2=int((bg.p_z < thr).sum()),
                          median1=np.nan, median2=np.nan, p=np.nan,
                          note=f"n at two-sided P of z < {thr:g}, held-out GPI and background"))
    for name, thr in [("p05", 0.05), ("bonf", BONF)]:   # sensitivity: the P values listed in the Loya et al. files
        tests.append(dict(test=f"heldout_{name}_file", n1=int((held.p < thr).sum()), n2=int((bg.p < thr).sum()),
                          median1=np.nan, median2=np.nan, p=np.nan,
                          note=f"n at listed p_value < {thr:g}, held-out GPI and background"))
    held = held.assign(bonferroni=held.p_z < BONF, bonferroni_file=held.p < BONF)
    held[["protein", "z", "beta", "p", "p_z", "bonferroni", "bonferroni_file", "lee_class"]].sort_values("z").to_csv(
        RES / "heldout_gpi.tsv", sep="\t", index=False)

    # alpha2delta rows
    a2n = catalog_n(list(A2D))
    a2 = [dict(accession=acc, protein=p, study=s, n=a2n[acc], **row_at(DL / f"a2d/{acc}.tsv", acc))
          for acc, (p, s) in A2D.items()]
    pd.DataFrame(a2).to_csv(RES / "a2d_rows.tsv", sep="\t", index=False)

    # eQTLGen whole blood, z for rs1063412-A
    eq = pd.read_csv(DL / "eqtlgen/eqtlgen_cis_rs1063412.tsv", sep="\t")
    if eq.empty:
        raise SystemExit("no eQTLGen rows for rs1063412")
    eq["z_A"] = np.where(eq.AssessedAllele == ALLELE, eq.Zscore, -eq.Zscore)
    eq[["GeneSymbol", "Gene", "z_A", "Pvalue", "NrCohorts", "NrSamples"]].sort_values("z_A").to_csv(
        RES / "eqtl_rs1063412.tsv", sep="\t", index=False)

    # PIGC expression credible sets in Open Targets (gene, exon, and transcript level), and the gene-level ones alone
    q = pd.read_csv(RES / "ot_qtl_rs1063412.tsv", sep="\t")
    ex = q[(q.gene == "PIGC") & (q.studyType == "eqtl")]
    ge = ex[ex.studyId.str.contains("_ge_")]
    tests.append(dict(test="pigc_eqtl", n1=len(ex), n2=int((ex.beta_rs1063412_A < 0).sum()),
                      median1=ex.beta_rs1063412_A.min(), median2=ex.beta_rs1063412_A.max(), p=np.nan,
                      note="PIGC expression sets (gene, exon, transcript) containing rs1063412; n lowered by A; min and "
                           "max beta"))
    tests.append(dict(test="pigc_eqtl_ge", n1=len(ge), n2=int((ge.beta_rs1063412_A < 0).sum()),
                      median1=ge.beta_rs1063412_A.min(), median2=ge.beta_rs1063412_A.max(), p=np.nan,
                      note="PIGC gene-level expression sets containing rs1063412; n lowered by A; min and max beta"))

    # Small extracts of downloaded files that 05_numbers.py reports, so that it reads results/ only
    ages = pd.read_csv(DL / "a2d/GCST90090359.tsv", sep="\t", dtype=str)
    r = ages[ages.base_pair_location.astype(int) == 172446311]   # rs2269615, the INTERVAL lead
    if len(r) != 1:
        raise SystemExit(f"AGES-Reykjavik rs2269615: {len(r)} rows")
    r = r.iloc[0]
    pd.DataFrame([dict(allele=r.effect_allele, beta=float(r.beta), af=float(r.effect_allele_frequency))]).to_csv(
        RES / "ages_rs2269615.tsv", sep="\t", index=False)
    ld = []
    for f in sorted((DL / "ensembl").glob("ld_rs1063412_*_GBR.json")):
        d = json.loads(f.read_text())
        if d:
            ld.append(dict(variant=f.stem.split("_")[2], r2=float(d[0]["r2"]), d_prime=float(d[0]["d_prime"])))
    pd.DataFrame(ld).to_csv(RES / "ld_gbr.tsv", sep="\t", index=False)
    vep = json.loads((DL / "ensembl/vep_1_172441827_A.json").read_text())[0]
    tc = [x for x in vep["transcript_consequences"] if x.get("gene_symbol") == "PIGC"
          and "missense_variant" in x["consequence_terms"]]
    if not tc:
        raise SystemExit("no PIGC missense consequence for rs1063412-A")
    x = tc[0]
    pd.DataFrame([dict(amino_acids=x["amino_acids"], protein_start=x["protein_start"], sift=x["sift_prediction"],
                       sift_score=x["sift_score"], polyphen=x["polyphen_prediction"],
                       polyphen_score=x["polyphen_score"])]).to_csv(RES / "vep_rs1063412.tsv", sep="\t", index=False)
    pd.DataFrame(tests).to_csv(RES / "tests.tsv", sep="\t", index=False)
    print(pd.DataFrame(tests).to_string(index=False))
    print(t[["protein", "fine_mapped", "gpi_any", "z", "beta", "p"]].sort_values("z").to_string(index=False))
    print(pd.DataFrame(a2).to_string(index=False))
    print(eq[["GeneSymbol", "z_A", "Pvalue", "NrSamples"]].to_string(index=False))


if __name__ == "__main__":
    main()
