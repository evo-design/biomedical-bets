"""Gene-level direction in MYL7: which way do other MYL7 variants move heart rate?

  - All of Us (European and all-ancestry) and Genebass (UK Biobank exomes): per-variant heart-rate (pulse-rate)
    results pooled by inverse-variance weighting within strata (pLoF; missense with allele frequency < 1e-4,
    1e-4 to 1e-3, >= 1e-3; synonymous with allele frequency < 1e-3 as a negative control), G118S excluded. Genebass reports beta and p only,
    so its SE is back-calculated from p.
  - AstraZeneca PheWAS portal (UK Biobank 470k exomes): gene-level collapsing models for pulse rate (field 102), the
    qualifying variants of the flexnonsynmtr model, and variant-level rows for N99S and G118S.
Writes results/gene_level_strata.tsv, aou_eur_variants.tsv, genebass_variants.tsv, az_gene_level_pulse.tsv,
variant_level_n99s_g118s.tsv and gene_level.json. Light (login node).
"""
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import D, RES, ivw, load_json

A = D / "api"
RES.mkdir(exist_ok=True)
G118S_ID = {"aou": "chr7-44139807-C-T", "gb": "7-44139807-C-T", "az": "7-44139807-C-T"}
N99S_ID = {"aou": "chr7-44140325-T-C", "gb": "7-44140325-T-C", "az": "7-44140325-T-C"}
PLOF = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost", "stop_lost"}
STRATA = ["pLoF", "missense_AF<1e-4", "missense_1e-4<=AF<1e-3", "missense_AF>=1e-3", "synonymous"]


# Coding exons of the canonical (MANE Select) MYL7 transcript, from GENCODE v44 (results/genes.tsv, 01_lookups.py).
_g = pd.read_csv(RES / "genes.tsv", sep="\t")
MYL7_CDS = _g[(_g.feature == "CDS") & (_g.gene == "MYL7")][["start", "end"]].values
CODING = {"missense_variant", "synonymous_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
          "inframe_insertion", "inframe_deletion", "protein_altering_variant", "stop_retained_variant"}


def canonical_consequence(cons, hgvsp, pos=None):
    """All of Us gives the most severe consequence over all transcripts, but its protein change on the canonical
    transcript (ENSP00000223364). Where that protein change is given, the class is taken from it, so that a change
    that is synonymous on the canonical transcript (p.Gly7=) is not counted as missense, and a missense change at an
    internal methionine (p.Met28Val) is not counted as start-lost. A coding consequence without a canonical protein
    change lies outside the canonical coding sequence (intronic there, coding only on another transcript), so it is
    classed as non-coding; the script stops if such a variant falls inside a canonical coding exon."""
    p = hgvsp.split(":p.")[-1] if isinstance(hgvsp, str) and ":p." in hgvsp else ""
    if not p:
        if isinstance(cons, str) and set(cons.split("&")) & CODING:
            if pos is not None and any(a <= pos <= b for a, b in MYL7_CDS):
                raise SystemExit(f"variant at {pos} is in a canonical coding exon but has no canonical protein change")
            return "non_coding_on_canonical"
        return cons
    if p.endswith("="):
        return "synonymous_variant"
    if re.fullmatch(r"Met1\?|Met1[A-Z][a-z]{2}", p):
        return "start_lost"
    if re.fullmatch(r"[A-Z][a-z]{2}\d+Ter", p):
        return "stop_gained"
    if "fs" in p:
        return "frameshift_variant"
    if re.fullmatch(r"[A-Z][a-z]{2}\d+[A-Z][a-z]{2}", p):
        return "missense_variant"
    return cons


def stratum(cons, af):
    c = set(cons.split("&")) if isinstance(cons, str) else set()
    if c & PLOF:
        return "pLoF"
    if "missense_variant" in c:
        return "missense_AF<1e-4" if af < 1e-4 else ("missense_1e-4<=AF<1e-3" if af < 1e-3 else "missense_AF>=1e-3")
    if "synonymous_variant" in c:
        return "synonymous" if af < 1e-3 else "other"      # rare synonymous only, like the Genebass mask
    return "other"


rows, vl = [], []
# ---------------------------------------------------------------- All of Us, heart-rate-mean
for anc in ["EUR", "meta"]:
    d = pd.DataFrame(load_json(A / f"aou_heart-rate-mean_{anc}_exome.json")["data"])
    if d.empty:
        raise SystemExit(f"no All of Us rows for {anc}")
    d["canonical_consequence"] = [canonical_consequence(c, h, int(v.split("-")[1]))
                                  for c, h, v in zip(d.consequence, d.hgvsp, d.variant_id)]
    d["stratum"] = [stratum(c, a) for c, a in zip(d.canonical_consequence, d.af)]
    if anc == "EUR":
        d[["variant_id", "consequence", "canonical_consequence", "hgvsp", "af", "allele_count", "beta", "se", "pvalue",
           "stratum"]].sort_values("variant_id").to_csv(
            RES / "aou_eur_variants.tsv", sep="\t", index=False, float_format="%.6g")
    ex = d[d.variant_id != G118S_ID["aou"]]
    for s in STRATA:
        r = ivw(ex[ex.stratum == s].beta, ex[ex.stratum == s].se)
        r.update(source=f"AoU_{anc}", stratum=s)
        rows.append(r)
    r = ivw(ex[ex.stratum.isin(["pLoF", "missense_AF<1e-4"])].beta, ex[ex.stratum.isin(["pLoF", "missense_AF<1e-4"])].se)
    r.update(source=f"AoU_{anc}", stratum="pLoF+missense_AF<1e-4")
    rows.append(r)
for anc, fn in [("EUR", "aou_heart-rate-mean_EUR_exome.json"), ("AFR", "aou_heart-rate-mean_AFR_exome.json"),
                ("AMR", "aou_heart-rate-mean_AMR_exome.json"), ("meta", "aou_heart-rate-mean_meta_exome.json")]:
    for x in load_json(A / fn)["data"]:
        for name, ids in [("N99S", N99S_ID), ("G118S", G118S_ID)]:
            if x["variant_id"] == ids["aou"]:
                vl.append(dict(source="All of Us", ancestry=anc, variant=name, beta=x["beta"], se=x["se"], p=x["pvalue"], af=x["af"]))

# ---------------------------------------------------------------- Genebass, pulse rate (field 102)
ga = load_json(A / "genebass_gene_analysis_102.json")
masks = []
mask_of = {}
for x in ga:
    masks.append(dict(mask=x["annotation"], n_variants=x.get("total_variants"), burden_beta=x.get("BETA_Burden"),
                      burden_p=x.get("Pvalue_Burden"), skato_p=x.get("Pvalue"), skat_p=x.get("Pvalue_SKAT")))
    for m in x.get("marker_ids", []):
        mask_of.setdefault(m, set()).add(x["annotation"])
gv = pd.DataFrame(load_json(A / "genebass_gene_variants_102.json"))
gv["se"] = [abs(b) / norm.isf(p / 2) if (p is not None and 0 < p < 1 and b) else np.nan for b, p in zip(gv.BETA, gv.Pvalue)]


def gb_stratum(v, af):
    m = mask_of.get(v, set())
    if "pLoF" in m:
        return "pLoF"
    if "missense|LC" in m:
        return "missense_AF<1e-4" if af < 1e-4 else ("missense_1e-4<=AF<1e-3" if af < 1e-3 else "missense_AF>=1e-3")
    if "synonymous" in m:
        return "synonymous" if af < 1e-3 else "other"
    return "other"


gv["stratum"] = [gb_stratum(v, a) for v, a in zip(gv.variant_id, gv.AF)]
gv.sort_values("variant_id").to_csv(RES / "genebass_variants.tsv", sep="\t", index=False, float_format="%.6g")
exg = gv[gv.variant_id != G118S_ID["gb"]]
for s in STRATA:
    r = ivw(exg[exg.stratum == s].BETA, exg[exg.stratum == s].se)
    r.update(source="Genebass", stratum=s)
    rows.append(r)
sel = exg.stratum.isin(["pLoF", "missense_AF<1e-4"])
r = ivw(exg[sel].BETA, exg[sel].se)
r.update(source="Genebass", stratum="pLoF+missense_AF<1e-4")
rows.append(r)
for name, ids in [("N99S", N99S_ID), ("G118S", G118S_ID)]:
    x = gv[gv.variant_id == ids["gb"]]
    if len(x) != 1:
        raise SystemExit(f"{name} not in Genebass")
    vl.append(dict(source="Genebass", ancestry="EUR", variant=name, beta=x.BETA.iloc[0], se=x.se.iloc[0], p=x.Pvalue.iloc[0], af=x.AF.iloc[0]))
strata = pd.DataFrame(rows)[["source", "stratum", "n", "beta", "se", "z", "p"]]
strata.to_csv(RES / "gene_level_strata.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- AstraZeneca PheWAS portal, 470k exomes
models = [m for m in load_json(A / "az_470k_v5_public_models.json")["data"] if m["kind"] == "gene_level"]
az = []
for m in models:
    j = load_json(A / f"az_470k_v5_public_glr_continuous_{m['name']}.json")["data"]["associations"]
    hits = [x for v in j.values() for x in v if x["phenotype_name"].startswith("102#")]
    if not hits:
        az.append(dict(model=m["name"], phenotype="102#Pulse rate automated reading", in_public_file=False))
        continue
    for x in hits:
        st = x.get("stats", {})
        az.append(dict(model=m["name"], phenotype=x["phenotype_name"], in_public_file=True, ancestry=x.get("ancestry"), beta=st.get("beta"),
                       se=st.get("beta_std"), ci_low=st.get("odds_ratio_lci"), ci_high=st.get("odds_ratio_uci"),
                       carriers=st.get("yes_qv"), n=x.get("samples"), p=x["pvalue"]))
az = pd.DataFrame(az).sort_values("model")
az.to_csv(RES / "az_gene_level_pulse.tsv", sep="\t", index=False, float_format="%.6g")
qv = load_json(A / "az_470k_qv_102_flexnonsynmtr.json")["data"]
carr = pd.DataFrame([dict(variant=v["variant_name"], aa=v["aa_change"], consequence=v["consequence_type"],
                          carriers=v["hetero_genotype"] + v["homo_genotype_minor"]) for v in qv["variants"]])
n99s_carr = int(carr[carr.variant == N99S_ID["az"]].carriers.sum())
j = load_json(A / "az_470k_v5_public_vlr_continuous_dominant.json")["data"]["associations"]
for v in j.values():
    for x in v:
        for name, ids in [("N99S", N99S_ID), ("G118S", G118S_ID)]:
            if x.get("variant_name") == ids["az"] and x["phenotype_name"].startswith("102#"):
                st = x["stats"]
                vl.append(dict(source="AstraZeneca 470k", ancestry=x.get("ancestry"), variant=name, beta=st.get("effect_size"),
                               se=st.get("effect_size_standard_error"), p=x["pvalue"], af=st.get("maf")))
vl = pd.DataFrame(vl).sort_values(["variant", "source", "ancestry"])
vl.to_csv(RES / "variant_level_n99s_g118s.tsv", sep="\t", index=False, float_format="%.6g")

out = dict(az_flexnonsynmtr=dict(n_variants=len(carr), carriers=int(carr.carriers.sum()), n99s_carriers=n99s_carr,
                                 n99s_share=n99s_carr / int(carr.carriers.sum()), p=qv["pvalue"],
                                 G118S_qualifies=bool((carr.variant == G118S_ID["az"]).any())),
           genebass_masks=masks)
with open(RES / "gene_level.json", "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True, default=float)
print(strata.to_string())
print(az.to_string())
print(vl.to_string())
print(json.dumps(out, indent=1, default=float)[:1500])
