#!/usr/bin/env python3
"""All computations for tada1-platelets (seconds on one core).

Reads the cached downloads in DATA/tada1-platelets/dl/ and writes small tables to results/ and the values quoted on
the page to results/numbers_01.json.

1. Gene burden. Genebass predicted loss-of-function (pLoF) burden results for TADA1 across the 28 UK Biobank
   blood-count fields that Genebass reports (inverse-normal transformed, both sexes). Signed z from the burden P.
2. Allelic series. Genebass per-variant results for TADA1 variants that LOFTEE calls high-confidence pLoF, for
   platelet count, mean platelet volume (MPV) and platelet distribution width (PDW). Per-variant standard errors are
   recovered from P (z = sqrt(chi2_1 quantile) with the sign of the effect). Among alleles with allele count >= 3, the
   share of the summed chi-square carried by the strongest allele, and the inverse-variance weighted (IVW) mean of the
   remaining alleles ("leave-top-out"), one-sided in the direction of the gene burden.
3. Germline check. gnomAD v4 allele counts for the two most common truncating alleles in genomes (which do not
   include UK Biobank) and exomes, by genetic ancestry group.
4. FinnGen. Release 12 platelet count rows in the TADA1 span: whether p.Arg200Ter is present, the only coding
   variant, and the rare intronic haplotype (variants with identical statistics) that lowers platelet count.
5. Mouse. IMPC heterozygous Tada1 platelet count result.
6. All of Us. Public "All by All" gene-burden results for TADA1 (pLoF mask, maximum minor allele frequency 0.1%,
   ancestry meta-analysis) for mean platelet volume and platelet count; signed z from the burden P and direction.
"""
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

from common import DL, RES, GENE, TRANSCRIPT, AOU_ANALYSES, AOU_MASK, BLOOD, PLATELET, VARIANT_FIELDS, TOP, SECOND, START, END

RES.mkdir(parents=True, exist_ok=True)
num = {}


def zsigned(p, beta):
    return np.sqrt(chi2.isf(np.clip(p, 1e-300, 1), 1)) * np.sign(beta)


# ---------------------------------------------------------------- 1. gene burden across blood-count traits
ph = json.loads((DL / f"genebass/phewas_{GENE}_pLoF.json").read_text())["phewas"]
rows = [r for r in ph if r["annotation"] == "pLoF" and r["trait_type"] == "continuous" and r["phenocode"] in BLOOD
        and r["modifier"] == "irnt" and r["pheno_sex"] == "both_sexes"]
bt = pd.DataFrame([{"field": r["phenocode"], "trait": BLOOD[r["phenocode"]], "beta_burden": r["BETA_Burden"],
                    "p_burden": r["Pvalue_Burden"], "p_skato": r["Pvalue"], "n_variants": r["total_variants"]}
                   for r in rows])
if bt.field.duplicated().any():
    raise RuntimeError("duplicate Genebass rows for a blood-count field")
bt["z"] = zsigned(bt.p_burden.values, bt.beta_burden.values)
bt["platelet"] = bt.field.isin(PLATELET)
bt = bt.sort_values("field").reset_index(drop=True)
bt.to_csv(RES / "burden_blood_traits.tsv", sep="\t", index=False, float_format="%.6g")
num["n_blood_traits"] = len(bt)
num["n_nonplatelet_traits"] = int((~bt.platelet).sum())
for f, k in PLATELET.items():
    r = bt[bt.field == f].iloc[0]
    num[f"burden_{k}_beta"], num[f"burden_{k}_p"], num[f"burden_{k}_z"] = r.beta_burden, r.p_burden, r.z
num["burden_n_variants"] = int(bt.n_variants.iloc[0])
rank = bt.assign(az=bt.z.abs()).sort_values("az", ascending=False).reset_index(drop=True)
num["burden_top3_are_mpv_pdw_plt"] = sorted(rank.field.iloc[:3]) == ["30080", "30100", "30110"]
nonplt = rank[~rank.platelet].iloc[0]
num["burden_best_nonplatelet_trait"] = nonplt.trait
num["burden_best_nonplatelet_p"] = nonplt.p_burden
num["burden_n_nonplatelet_p_lt_0.01"] = int((~rank.platelet & (rank.p_burden < 0.01)).sum())

# ---------------------------------------------------------------- 2. allelic series
vq = pd.DataFrame(json.loads((DL / f"genebass/variant_qc_{GENE}.json").read_text()))
hc = vq[vq.lof == "HC"][["variant_id", "consequence", "hgvsp", "hgvsc"]].copy()
num["n_hc_plof_in_qc"] = len(hc)


def protein_pos(r):
    m = re.search(r"p\.[A-Z][a-z]{2}(\d+)", r.hgvsp or "") if isinstance(r.hgvsp, str) else None
    if m:
        return int(m.group(1))
    m = re.search(r"c\.(\d+)", r.hgvsc)       # splice variants: codon of the adjacent coding base
    return (int(m.group(1)) - 1) // 3 + 1


hc["protein_pos"] = hc.apply(protein_pos, axis=1)
num["protein_length"] = json.loads((DL / f"ensembl/{TRANSCRIPT}.json").read_text())["Translation"]["length"]
hc["label"] = [h.split(":")[1] if isinstance(h, str) else c.split(":")[1] for h, c in zip(hc.hgvsp, hc.hgvsc)]
tabs = []
for f in VARIANT_FIELDS:
    va = pd.DataFrame(json.loads((DL / f"genebass/variants_{GENE}_{f}.json").read_text()))
    m = hc.merge(va, on="variant_id", how="inner")
    m = m[m.Pvalue.notna() & m.BETA.notna()].copy()
    m["field"], m["trait"] = f, PLATELET[f]
    tabs.append(m)
vt = pd.concat(tabs, ignore_index=True)
vt["z"] = zsigned(vt.Pvalue.values, vt.BETA.values)
vt["se"] = np.abs(vt.BETA / vt.z)
vt = vt.sort_values(["field", "protein_pos", "variant_id"]).reset_index(drop=True)
vt[["field", "trait", "variant_id", "label", "consequence", "protein_pos", "AC", "AF", "BETA", "se", "z", "Pvalue"]] \
    .to_csv(RES / "variants_platelet.tsv", sep="\t", index=False, float_format="%.6g")

mpv = vt[vt.field == "30100"]
num["n_hc_plof_tested"] = len(mpv)
num["hc_plof_sum_ac"] = float(mpv.AC.sum())
num["hc_plof_sum_af"] = float(mpv.AF.sum())
num["hc_plof_carrier_frac_approx"] = 2 * float(mpv.AF.sum())   # heterozygous carriers, no homozygotes observed
num["n_hc_plof_ac3"] = int((mpv.AC >= 3).sum())

series = []
for f, k in [("30100", "mpv"), ("30080", "plt"), ("30110", "pdw")]:
    d = vt[(vt.field == f)]
    sgn = np.sign(num[f"burden_{k}_beta"])
    a3 = d[d.AC >= 3].sort_values("Pvalue").reset_index(drop=True)
    a3["chisq"] = a3.z ** 2
    top = a3.iloc[0]
    if top.variant_id != TOP:
        raise RuntimeError(f"unexpected strongest allele for {k}: {top.variant_id}")
    rest = a3.iloc[1:]
    w = 1 / rest.se ** 2
    b = float((w * rest.BETA).sum() / w.sum()); se = float(np.sqrt(1 / w.sum()))
    wa = 1 / d.se ** 2
    ba = float((wa * d.BETA).sum() / wa.sum()); sea = float(np.sqrt(1 / wa.sum()))
    rec = {"trait": k, "top_share_ac3": float(top.chisq / a3.chisq.sum()), "n_rest_ac3": len(rest),
           "lto_beta": b, "lto_se": se, "lto_z": b / se, "lto_p_one_sided": float(norm.sf(sgn * b / se)),
           "all_beta": ba, "all_se": sea, "all_z": ba / sea, "all_p": float(2 * norm.sf(abs(ba / sea))),
           "n_all": len(d), "n_same_direction_ac3": int((np.sign(a3.BETA) == sgn).sum()), "n_ac3": len(a3)}
    series.append(rec)
    for kk, vv in rec.items():
        if kk != "trait":
            num[f"series_{k}_{kk}"] = vv
    for vid, tag in [(TOP, "top"), (SECOND, "second")]:
        r = d[d.variant_id == vid].iloc[0]
        num[f"{tag}_{k}_beta"], num[f"{tag}_{k}_se"], num[f"{tag}_{k}_p"] = float(r.BETA), float(r.se), float(r.Pvalue)
        num[f"{tag}_ac"] = float(r.AC)
pd.DataFrame(series).to_csv(RES / "allelic_series.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 3. gnomAD germline check
gt = []
for vid, tag in [(TOP, "top"), (SECOND, "second")]:
    g = json.loads((DL / f"gnomad/{vid}.json").read_text())["data"]["variant"]
    for src in ("exome", "genome"):
        num[f"gnomad_{tag}_{src}_ac"], num[f"gnomad_{tag}_{src}_an"] = g[src]["ac"], g[src]["an"]
        num[f"gnomad_{tag}_{src}_af"] = g[src]["ac"] / g[src]["an"]
        for p in g[src]["populations"]:
            if "_" in p["id"] or p["id"] in ("XX", "XY"):
                continue
            gt.append({"variant_id": vid, "allele": tag, "source": src, "group": p["id"], "ac": p["ac"], "an": p["an"]})
gt = pd.DataFrame(gt).sort_values(["allele", "source", "group"]).reset_index(drop=True)
gt["af"] = gt.ac / gt.an
gt.to_csv(RES / "gnomad_ancestry.tsv", sep="\t", index=False, float_format="%.6g")
tg = gt[(gt.allele == "top") & (gt.source == "genome")].set_index("group")
num["gnomad_top_genome_groups_with_carriers"] = sorted(tg.index[tg.ac > 0])
for grp in ("afr", "amr", "fin", "nfe"):
    num[f"gnomad_top_genome_{grp}_ac"], num[f"gnomad_top_genome_{grp}_an"] = int(tg.loc[grp, "ac"]), int(tg.loc[grp, "an"])
te = gt[(gt.allele == "top") & (gt.source == "exome")].set_index("group")
num["gnomad_top_exome_fin_ac"], num["gnomad_top_exome_fin_an"] = int(te.loc["fin", "ac"]), int(te.loc["fin", "an"])
num["gnomad_top_exome_fin_af"] = te.loc["fin", "ac"] / te.loc["fin", "an"]

# ---------------------------------------------------------------- 4. FinnGen R12 platelet count
fg = pd.read_csv(DL / "finngen/finngen_R12_3007461_TADA1.tsv", sep="\t")
fg.columns = [c.lstrip("#") for c in fg.columns]
fg["variant_id"] = fg.chrom.astype(str) + "-" + fg.pos.astype(str) + "-" + fg.ref + "-" + fg.alt
fg = fg[(fg.pos >= START) & (fg.pos <= END)]
num["finngen_n_rows"] = len(fg)
num["finngen_has_top"] = bool((fg.variant_id == TOP).any())
num["finngen_has_hc_plof"] = bool(fg.variant_id.isin(hc.variant_id).any())
cod = fg.merge(vq[["variant_id", "consequence", "hgvsp"]], on="variant_id", how="left")
coding = cod[cod.consequence.isin(["missense_variant", "stop_gained", "frameshift_variant",
                                   "splice_donor_variant", "splice_acceptor_variant"])]
num["finngen_n_coding"] = len(coding)
if len(coding) == 1:
    r = coding.iloc[0]
    num["finngen_coding_label"] = r.hgvsp.split(":")[1]
    num["finngen_coding_beta"], num["finngen_coding_se"] = float(r.beta), float(r.sebeta)
    num["finngen_coding_p"], num["finngen_coding_af"] = float(r.pval), float(r.af_alt)
rare = fg[fg.af_alt < 0.005].copy()
rare["key"] = rare.beta.round(3).astype(str) + "|" + rare.sebeta.round(3).astype(str) + "|" + rare.af_alt.round(5).astype(str)
grp = rare[rare.pval < 1e-3].groupby("key").size().sort_values(ascending=False)
hap = rare[rare.key == grp.index[0]].sort_values("pos")
hap.drop(columns="key").to_csv(RES / "finngen_haplotype.tsv", sep="\t", index=False, float_format="%.6g")
num["finngen_hap_n_variants"] = len(hap)
num["finngen_hap_beta"] = float(hap.beta.median()); num["finngen_hap_se"] = float(hap.sebeta.median())
num["finngen_hap_p"] = float(hap.pval.median()); num["finngen_hap_af"] = float(hap.af_alt.median())
num["finngen_hap_span_bp"] = int(hap.pos.max() - hap.pos.min())
num["finngen_hap_consequences_noncoding"] = bool(hap.merge(vq[["variant_id", "consequence"]], on="variant_id",
                                                           how="left").consequence.isin(
    ["missense_variant", "stop_gained", "frameshift_variant"]).sum() == 0)
# Position relative to the canonical transcript (Ensembl record, GRCh38): exonic if any reference base lies in an
# exon (UTRs included), intronic if inside the transcript span and in no exon.
tx = json.loads((DL / f"ensembl/{TRANSCRIPT}.json").read_text())
exons = [(e["start"], e["end"]) for e in tx["Exon"]]
hap_end = hap.pos + hap.ref.str.len() - 1
in_exon = np.array([any(s <= e1 and b >= e0 for e0, e1 in exons) for s, b in zip(hap.pos, hap_end)])
in_tx = ((hap.pos >= tx["start"]) & (hap_end <= tx["end"])).values
num["finngen_hap_n_exonic"] = int(in_exon.sum())
num["finngen_hap_n_intronic"] = int((in_tx & ~in_exon).sum())
fg[["variant_id", "pos", "af_alt", "beta", "sebeta", "pval"]].sort_values("pos") \
    .to_csv(RES / "finngen_region.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- 5. IMPC heterozygous Tada1
docs = json.loads((DL / "impc/statistical_result_Tada1_hematology.json").read_text())["response"]["docs"]
pc = [d for d in docs if d["parameter_name"] == "Platelet count" and d.get("status") == "Successful"]
if len(pc) != 1:
    raise RuntimeError(f"expected one processed IMPC platelet-count result, found {len(pc)}")
pc = pc[0]
num["impc_zygosity"] = pc["zygosity"]
num["impc_plt_p"] = pc["p_value"]
num["impc_plt_estimate"] = pc["genotype_effect_parameter_estimate"]
num["impc_n_mutants"] = pc.get("female_mutant_count", 0) + pc.get("male_mutant_count", 0)
num["impc_n_controls"] = pc.get("female_control_count", 0) + pc.get("male_control_count", 0)
num["impc_center"] = pc["phenotyping_center"]

# ---------------------------------------------------------------- 6. All of Us gene burden
arows = json.loads((DL / f"aou/gene_phewas_{GENE}.json").read_text())["data"]
ao = []
for aid, k in AOU_ANALYSES.items():
    sel = [r for r in arows if r["analysis_id"] == aid and r["annotation"] == AOU_MASK[0]
           and r["max_maf"] == AOU_MASK[1] and r["ancestry_group"] == "meta"]
    if len(sel) != 1:
        raise RuntimeError(f"expected one All of Us row for {aid}, found {len(sel)}")
    r = sel[0]
    meta = json.loads((DL / f"aou/analysis_{aid}.json").read_text())
    meta = [m for m in meta if m["ancestry_group"] == "META"][0]
    sgn = {"positive": 1, "negative": -1}[r["burden_direction"]]
    z = sgn * float(norm.isf(r["pvalue_burden"] / 2))
    num[f"aou_{k}_p"], num[f"aou_{k}_z"], num[f"aou_{k}_mac"] = r["pvalue_burden"], z, r["mac"]
    num[f"aou_{k}_n"] = meta["n_cases"]
    num[f"aou_{k}_p_one_sided"] = float(norm.sf(z * np.sign(num[f"burden_{k}_beta"])))
    ao.append({"trait": k, "cohort": "All of Us", "z": z, "p": r["pvalue_burden"], "mac": r["mac"], "n": meta["n_cases"]})
    ao.append({"trait": k, "cohort": "UK Biobank", "z": num[f"burden_{k}_z"], "p": num[f"burden_{k}_p"],
               "mac": float("nan"), "n": float("nan")})
pd.DataFrame(ao).to_csv(RES / "burden_two_cohorts.tsv", sep="\t", index=False, float_format="%.6g")

json.dump(num, open(RES / "numbers_01.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(num, indent=1, sort_keys=True, default=float))
