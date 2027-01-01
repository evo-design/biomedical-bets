"""Step 2: the effect of the rs6048 G allele (Ala148) on factor IX as read by each assay, the cross-platform controls,
and the allele-coding check of a published Olink table.

Outputs
  results/assay_effects.tsv   rs6048-G effect on factor IX (SD units per allele) by assay and cohort, with 95% CIs
  results/cross_platform.tsv  every factor IX pQTL of Eldjarn et al. 2023 measured on both Olink (UK Biobank) and
                              SomaScan (Iceland): effect of the same allele on each platform
  results/somascan_cis.tsv    Iceland SomaScan cis pQTLs of the two factor IX aptamers (Eldjarn ST19)
  results/olink_somascan_corr.tsv  same-person Spearman correlation of the Olink and SomaScan factor IX assays (ST6)
  results/cai_coding.tsv      Cai et al. 2025 Table S2: sign of the NHW beta against the UK Biobank Pharma Proteomics
                              Project (UKB-PPP) alternative-allele beta for strong common cis pQTLs led by the same variant
  results/cai_f9.tsv          Cai et al. 2025 factor IX rows, with betas re-expressed for the G allele of rs6048
  results/ukbppp_f9_cs_leads.tsv  lead variant of each UKB-PPP factor IX credible set (Open Targets 26.12), ranked by P
  results/rs6048_vep.tsv      Ensembl VEP protein change of rs6048 on the canonical F9 transcript (precursor and mature
                              residue numbers)

Allele conventions. FinnGen and Open Targets give effects for the alternative allele of chrom_pos_ref_alt (G for
rs6048). Eldjarn et al. give effects for the minor allele (Amin; G for rs6048, MAF about 30%). The NEO study gives
effects for the effect allele G. Cai et al. list each variant as chr:pos_REF,ALT without naming the effect allele;
the coding check below shows that their betas are for the first-listed (reference) allele, so their rs6048 betas are
sign-flipped to refer to G. Where a table gives only an effect and a P value, the standard error is |beta| / z with z
the two-sided normal quantile of P.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import openpyxl  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import norm  # noqa: E402
from common import DL, RES, RS6048, TAB, UKBPPP_F9, write_tsv  # noqa: E402

NEO_SD = 19.07       # SD of FIX activity (%) in the NEO study, Table 1 of the paper (cited)
NEO_N = 5341         # NEO participants analyzed (cited: Han et al. 2024 abstract; in cited_numbers.tsv, not numbers.json)


def se_from_p(b, p):
    z = norm.isf(float(p) / 2)
    if not np.isfinite(z) or z <= 0:
        raise ValueError(f"cannot derive SE from beta {b} and P {p}")
    return abs(float(b)) / z


def p_from(b, se):
    return 2 * norm.sf(abs(b / se))


def fg_pqtl(name):
    x = pd.read_csv(DL / "finngen_pqtl" / f"{name}_F9region.tsv", sep="\t")
    r = x[(x["POS"] == RS6048["pos"]) & (x["REF"] == RS6048["ref"]) & (x["ALT"] == RS6048["alt"])]
    if len(r) != 1:
        raise RuntimeError(f"{name}: {len(r)} rows for rs6048")
    return r.iloc[0]


# ------------------------------------------------------------------ protein change of rs6048 (Ensembl VEP)
# Factor IX is made with a 46-residue prepropeptide (UniProt P00740: signal peptide 1-28, propeptide 29-46), so mature
# residue = precursor residue - 46.
PREPRO = 46
vep = pd.read_json(DL / "ensembl" / "vep_rs6048.json")
tc = [t for t in vep.loc[0, "transcript_consequences"] if t.get("gene_symbol") == "F9" and t.get("canonical") == 1]
if len(tc) != 1 or "missense_variant" not in tc[0]["consequence_terms"]:
    raise RuntimeError(f"VEP rs6048: expected one canonical F9 missense consequence, got {tc}")
ref_aa, alt_aa = tc[0]["amino_acids"].split("/")
write_tsv(pd.DataFrame([dict(rsid=RS6048["rsid"], allele_string=vep.loc[0, "allele_string"],
                             transcript=tc[0]["transcript_id"], amino_acids=tc[0]["amino_acids"],
                             precursor_residue=int(tc[0]["protein_start"]),
                             mature_residue=int(tc[0]["protein_start"]) - PREPRO)]), RES / "rs6048_vep.tsv")
if (ref_aa, alt_aa, int(tc[0]["protein_start"]) - PREPRO) != ("T", "A", 148):
    raise RuntimeError(f"VEP rs6048: {tc[0]['amino_acids']} at precursor {tc[0]['protein_start']}, not Thr148Ala")

rows = []


def add(platform, cohort, b, se, p, n, source, note=""):
    rows.append(dict(platform=platform, cohort=cohort, beta=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se, p=p,
                     log10p=-np.log10(p) if p > 0 else np.nan, n=n, source=source, note=note))


# ------------------------------------------------------------------ Olink
ot = pd.read_csv(TAB / "ot_ukbppp_f9_cs.tsv", sep="\t")
o = ot[ot["variantId"] == RS6048["vid"]]
if len(o) != 1:
    raise RuntimeError(f"UKB-PPP F9: {len(o)} rows for rs6048")
o = o.iloc[0]
# the rs6048 row of the UKB-PPP factor IX credible set (conditional effect and PIP), kept in results/ for 08_numbers.py
write_tsv(ot[ot["variantId"] == RS6048["vid"]], RES / "ukbppp_f9_cs_rs6048.tsv")
# the lead row of every UKB-PPP factor IX credible set, ranked by P, so that "the strongest signal" is on record
leads = ot[ot["variantId"] == ot["leadVariantId"]].copy()
if leads["credibleSetId"].nunique() != len(leads) or set(leads["credibleSetId"]) != set(ot["credibleSetId"]):
    raise RuntimeError("UKB-PPP F9: expected exactly one lead row per credible set")
leads["log10p"] = -(np.log10(leads["pValueMantissa"]) + leads["pValueExponent"])
leads = leads.sort_values("log10p", ascending=False).reset_index(drop=True)
leads.insert(0, "rank_by_p", np.arange(1, len(leads) + 1))
write_tsv(leads[["rank_by_p", "credibleSetId", "leadVariantId", "pValueMantissa", "pValueExponent", "log10p",
                 "reportedBeta", "posteriorProbability"]], RES / "ukbppp_f9_cs_leads.tsv")
if leads.loc[0, "leadVariantId"] != RS6048["vid"]:
    raise RuntimeError("UKB-PPP F9: rs6048 does not lead the strongest factor IX credible set")
log10p_ukb = -(np.log10(o["pValueMantissa"]) + o["pValueExponent"])
rows.append(dict(platform="Olink", cohort="UK Biobank (UKB-PPP)", beta=o["reportedBeta"], se=o["reportedStandardError"],
                 lo=o["reportedBeta"] - 1.96 * o["reportedStandardError"],
                 hi=o["reportedBeta"] + 1.96 * o["reportedStandardError"], p=0.0, log10p=log10p_ukb,
                 n=int(o["sampleSize"]), source=f"Open Targets 26.12 {UKBPPP_F9}",
                 note=f"conditional beta {o['conditionalBeta']:.4f}; PIP {o['posteriorProbability']:.3f}"))

r = fg_pqtl("Olink_Batch1_F9")
add("Olink", "FinnGen", r["BETA"], r["SE"], r["P"], int(r["N"]), "FinnGen R10 pQTL Olink_Batch1_F9")

e25 = pd.read_csv(TAB / "eld_ST25_f9.tsv", sep="\t", dtype=str)
e = e25[e25["rsName"] == "rs6048"].iloc[0]
if e["Amin"] != "G":
    raise RuntimeError("Eldjarn ST25: rs6048 minor allele is not G")
b = float(e["Effect_Amin_Iceland"]); p = float(e["Pval_Iceland"])
add("Olink", "Iceland", b, se_from_p(b, p), p, np.nan, "Eldjarn 2023 ST25",
    f"UK Biobank (Eldjarn) {float(e['Effect_Amin_UK']):+.3f}, log10P {e['Log10_Pval_UK']}")

# Cai et al. 2025, Table S2
wb = openpyxl.load_workbook(DL / "cai2025" / "13059_2025_3671_MOESM1_ESM.xlsx", read_only=True, data_only=True)
t = list(wb["S2.pQTL"].iter_rows(values_only=True))
wb.close()
cai = pd.DataFrame(t[1:], columns=t[0])
for c in ["NHW.beta", "NHW.p.value", "AA.beta", "AA.p.value", "Combined.beta", "Combined.p.value",
          "EUR.AF (GNOMAD v3 Non-Finnish European)", "AFR.AF (GNOMAD v3 African)", "NHW.n", "AA.n"]:
    cai[c] = pd.to_numeric(cai[c], errors="coerce")
c6 = cai[(cai["SNP"] == "chrX:139551121_A,G") & (cai["Assay"] == "F9")]
if len(c6) != 1:
    raise RuntimeError(f"Cai Table S2: {len(c6)} rows for rs6048 / F9")
c6 = c6.iloc[0]
for lab, pre in [("Framingham, non-Hispanic White", "NHW"), ("WHI, African American", "AA")]:
    b = -c6[f"{pre}.beta"]; p = c6[f"{pre}.p.value"]
    add("Olink", lab, b, se_from_p(b, p), p, int(c6[f"{pre}.n"]), "Cai 2025 Table S2 (sign flipped to G)",
        f"table beta {c6[f'{pre}.beta']:+.4f} for the reference allele A")
f9rows = cai[cai["Assay"] == "F9"].copy()
f9rows["beta_NHW_for_alt"] = -f9rows["NHW.beta"]
f9rows["beta_AA_for_alt"] = -f9rows["AA.beta"]
write_tsv(f9rows[["SNP", "rsid", "EUR.AF (GNOMAD v3 Non-Finnish European)", "AFR.AF (GNOMAD v3 African)", "cistrans",
                  "NHW.n", "NHW.beta", "NHW.p.value", "AA.n", "AA.beta", "AA.p.value", "Combined.beta",
                  "Combined.p.value", "beta_NHW_for_alt", "beta_AA_for_alt"]], RES / "cai_f9.tsv")

# ------------------------------------------------------------------ SomaScan
e30 = pd.read_csv(TAB / "eld_ST30_f9.tsv", sep="\t", dtype=str)
e = e30[e30["rsName"] == "rs6048"].iloc[0]
if e["Amin"] != "G" or e["SeqId"] != "5307_12":
    raise RuntimeError("Eldjarn ST30: unexpected rs6048 row")
b = float(e["effect_Amin_IS"]); p = float(e["P_IS"])
add("SomaScan", "Iceland (aptamer 5307-12)", b, se_from_p(b, p), p, np.nan, "Eldjarn 2023 ST30")
for seq in ["5307.12", "4876.32"]:
    r = fg_pqtl(f"SomaScan_Batch2_seq.{seq}")
    add("SomaScan", f"FinnGen (aptamer {seq.replace('.', '-')})", r["BETA"], r["SE"], r["P"], int(r["N"]),
        f"FinnGen R10 pQTL SomaScan_Batch2_seq.{seq}")

# ------------------------------------------------------------------ clotting activity (NEO)
wb = openpyxl.load_workbook(DL / "neo2024" / "JHA2-5-47-s001.xlsx", read_only=True, data_only=True)
neo = {}
for sheet in ["Sup Table 1", "Sup Table 2", "Sup Table 3"]:
    neo[sheet] = list(wb[sheet].iter_rows(values_only=True))
wb.close()
s1 = [x for x in neo["Sup Table 1"] if x and x[2] == "rs6048"]
if not s1 or any(x[6] != "G" for x in s1):
    raise RuntimeError("NEO Table S1: rs6048 effect allele is not G")
neo_eaf = [x[8] for x in s1]
for sheet, model in [("Sup Table 3", "adjusted"), ("Sup Table 2", "crude")]:
    t = neo[sheet]
    hdr = t[2]; i = hdr.index("FIX")
    r = [x for x in t[3:] if x and x[2] == "rs6048"]
    if len(r) != 1:
        raise RuntimeError(f"NEO {sheet}: {len(r)} rows for rs6048")
    s = r[0][i]
    b_pct = float(s.split("(")[0]); lo_pct, hi_pct = [float(v) for v in s.split("(")[1].rstrip(")").split(",")]
    se_pct = (hi_pct - lo_pct) / (2 * 1.96)
    p = p_from(b_pct, se_pct)
    if model == "adjusted":
        add("Clotting activity", "NEO (Netherlands)", b_pct / NEO_SD, se_pct / NEO_SD, p, NEO_N,
            "NEO 2024 Table S3 (adjusted), % per G allele / SD 19.07",
            f"{b_pct:+.2f}% (95% CI {lo_pct:+.2f} to {hi_pct:+.2f}); EAF {neo_eaf}")
    neo[model] = dict(b_pct=b_pct, lo_pct=lo_pct, hi_pct=hi_pct, p=p, b_sd=b_pct / NEO_SD, lo_sd=lo_pct / NEO_SD,
                      hi_sd=hi_pct / NEO_SD)
write_tsv(pd.DataFrame([dict(model=m, **neo[m]) for m in ["adjusted", "crude"]]), RES / "neo_fix_activity.tsv")

ae = pd.DataFrame(rows)
write_tsv(ae, RES / "assay_effects.tsv")
print(ae[["platform", "cohort", "beta", "lo", "hi", "p", "log10p", "n"]].round(4).to_string(index=False))

# ------------------------------------------------------------------ cross-platform pQTLs (Eldjarn ST30 and ST31)
cp = []
for _, e in e30.iterrows():
    cp.append(dict(table="ST30 (Olink UK lead, SomaScan Iceland lookup)", rsid=e["rsName"], chrom=e["Chrom"],
                   pos=int(e["Pos_UK"]), cis_trans=e["cis_trans"], genes=e["close_genes"], allele=e["Amin"],
                   aptamer=e["SeqId"].replace("_", "-"), olink=float(e["effect_Amin_UK"]),
                   somascan=float(e["effect_Amin_IS"]), p_olink=float(e["P_UK"]), p_somascan=float(e["P_IS"])))
e31 = pd.read_csv(TAB / "eld_ST31_f9.tsv", sep="\t", dtype=str)
for _, e in e31.iterrows():
    cp.append(dict(table="ST31 (SomaScan Iceland lead, Olink UK lookup)", rsid=e["rsName"], chrom=e["Chrom"],
                   pos=int(e["Pos_UK"]), cis_trans=e["cis_trans"], genes=e["close_genes"], allele=e["Amin"],
                   aptamer=e["SeqId"].replace("_", "-"), olink=float(e["effect_Amin_UK"]),
                   somascan=float(e["effect_Amin_IS"]), p_olink=float(e["P_UK"]), p_somascan=float(e["P_IS"])))
cp = pd.DataFrame(cp).sort_values(["cis_trans", "chrom", "pos", "aptamer"]).reset_index(drop=True)
cp["allele"] = cp["allele"].replace({"TRUE": "T"})  # the workbook stores some T alleles as the text "TRUE"
if not cp["allele"].isin(["A", "C", "G", "T"]).all():
    raise RuntimeError(f"Eldjarn ST30/ST31: unexpected Amin values {sorted(set(cp['allele']))}")
cp["ratio_soma_to_olink"] = cp["somascan"] / cp["olink"]
write_tsv(cp, RES / "cross_platform.tsv")
print(cp[["rsid", "cis_trans", "genes", "aptamer", "olink", "somascan", "ratio_soma_to_olink"]].to_string(index=False))

# ------------------------------------------------------------------ SomaScan cis pQTLs (ST19) and ST6 correlation
e19 = pd.read_csv(TAB / "eld_ST19_f9.tsv", sep="\t", dtype=str)
cis = e19[e19["cis_trans"] == "cis"][["SeqId", "variant", "chr_var", "pos_var", "Amin", "Amaj", "MAF_PC", "beta_adj",
                                      "beta_unadj", "mLog10pval_adj", "mLog10pval_unadj", "LD_class",
                                      "Effect_in_joint_model", "P-value_joint_model"]].copy()
cis["has_rs6048_in_LD_class"] = cis["LD_class"].str.contains(r"\brs6048\b", regex=True)
cis["has_rs12008759_in_LD_class"] = cis["LD_class"].str.contains(r"\brs12008759\b", regex=True)
write_tsv(cis.sort_values(["SeqId", "pos_var"]), RES / "somascan_cis.tsv")
print(cis.drop(columns="LD_class").to_string(index=False))
e6 = pd.read_csv(TAB / "eld_ST6_f9.tsv", sep="\t", dtype=str)
write_tsv(e6[["seqid", "oid", "target", "olink_nonnorm_corr", "olink_nonnorm_pval", "olink_smpnorm_corr"]]
          .sort_values("seqid"), RES / "olink_somascan_corr.tsv")

# ------------------------------------------------------------------ Cai et al. allele-coding check
eaf = cai["EUR.AF (GNOMAD v3 Non-Finnish European)"]
sel = cai[(cai["cistrans"] == "cis") & (cai["NHW.p.value"] < 1e-20) & (eaf > 0.05) & (eaf < 0.95)
          & (cai["chr"] != "chrX")]
sel = sel.sort_values(["NHW.p.value", "SNP"]).drop_duplicates("Assay").head(80)
leads = pd.read_csv(TAB / "ot_ukbppp_leads.tsv", sep="\t")
parts = leads["studyId"].str.split("_")
leads["symbol"] = parts.apply(lambda x: "_".join(x[3:-3]))
cc = []
for _, r in sel.iterrows():
    chrom, rest = str(r["SNP"]).split(":"); pos, alleles = rest.split("_"); a1, a2 = alleles.split(",")
    vid = f"{chrom.replace('chr', '')}_{pos}_{a1}_{a2}"
    hit = leads[(leads["symbol"] == r["Assay"]) & (leads["variantId"] == vid)]
    if len(hit) == 0:
        cc.append(dict(snp=r["SNP"], assay=r["Assay"], vid=vid, cai_nhw_beta=r["NHW.beta"], cai_nhw_p=r["NHW.p.value"],
                       eur_af=r["EUR.AF (GNOMAD v3 Non-Finnish European)"], status="not a UKB-PPP lead"))
        continue
    h = hit.iloc[0]
    cc.append(dict(snp=r["SNP"], assay=r["Assay"], vid=vid, cai_nhw_beta=r["NHW.beta"], cai_nhw_p=r["NHW.p.value"],
                   eur_af=r["EUR.AF (GNOMAD v3 Non-Finnish European)"], ukbppp_beta_alt=h["reportedBeta"],
                   ukbppp_study=h["studyId"], sign_agree=bool(np.sign(h["reportedBeta"]) == np.sign(r["NHW.beta"])),
                   status="compared"))
cc = pd.DataFrame(cc)
write_tsv(cc, RES / "cai_coding.tsv")
c = cc[cc["status"] == "compared"]
if len(c) < 10:
    raise RuntimeError(f"only {len(c)} Cai variants could be compared")
print(f"Cai coding check: {len(sel)} candidates, {len(c)} compared, sign agree {int(c['sign_agree'].sum())}, "
      f"opposite {int((~c['sign_agree'].astype(bool)).sum())}")
