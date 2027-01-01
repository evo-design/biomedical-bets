"""Tables from the fetched summary statistics and API records.

Outputs (results/):
  protein_effects.tsv    effect of the named allele at each of the three sites on 26 plasma proteins (Loya et al.)
  gallstone_effects.tsv  gallstone disease log-odds of the named allele at each site (UK Biobank WGS, FinnGen R12)
  ot_credible_sets.tsv   Open Targets credible sets that contain rs11239528: UKB-PPP proteins, gallstone disease,
                         sulfated bile acids, and eQTLs of WASHC2C and MARCHF8
  coloc.tsv              colocalisation rows of the four UKB-PPP protein credible sets with gallstone disease, sulfated
                         bile acids, trimethyl-5-aminovalerate, total and HDL cholesterol, and eQTLs of WASHC2C and
                         MARCHF8
  gtex_eqtl.tsv          GTEx v10 effect of rs11239528-G on WASHC2C and MARCHF8 in five tissues
"""
import glob
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (API, DL, GALL, GTEX_GENES, GTEX_TISSUES, LOYA, MODULE, OT_VARIANT, OTHER_EPI, SITES,  # noqa: E402
                    SUBSTRATES, api, load_site_file, site_effect, write_tsv)

GROUP = {**{p: "module" for p in MODULE}, **{p: "substrate" for p in SUBSTRATES}, **{p: "other" for p in OTHER_EPI}}

# ---------------------------------------------------------------- plasma proteins (Loya et al. 2025)
rows = []
for prot, acc in LOYA.items():
    d = load_site_file(DL / "loya" / f"{prot}_{acc}.tsv")
    st = api(f"gwascat_study_{acc}.json")
    if prot.upper() not in st["disease_trait"].upper():
        raise RuntimeError(f"{acc} is '{st['disease_trait']}', not {prot}")
    for site in SITES:
        b, se, p = site_effect(d, site)
        n = d.loc[d.base_pair_location.astype(int) == SITES[site][1], "n"].astype(float).iloc[0]
        rows.append({"protein": prot, "group": GROUP[prot], "site": site, "rsid": SITES[site][4],
                     "allele": SITES[site][2], "beta": b, "se": se, "p": p, "n": int(n), "accession": acc})
P = pd.DataFrame(rows).sort_values(["site", "group", "protein"]).reset_index(drop=True)
write_tsv(P, "protein_effects.tsv")

# ---------------------------------------------------------------- gallstone disease
rows = []
d = load_site_file(DL / "gallstones" / f"UKB_{GALL['UKB'][0]}.tsv")
for site in SITES:
    b, se, p = site_effect(d, site)
    rows.append({"cohort": "UKB", "site": site, "rsid": SITES[site][4], "allele": SITES[site][2], "beta": b,
                 "se": se, "p": p})
d = load_site_file(DL / "gallstones" / "FinnGen_R12_K11_CHOLELITH.tsv")
for site in SITES:
    b, se, p = site_effect(d, site, chrom_col="chrom", pos_col="pos", ea_col="alt", oa_col="ref", b_col="beta",
                           se_col="sebeta", p_col="pval")
    rows.append({"cohort": "FinnGen", "site": site, "rsid": SITES[site][4], "allele": SITES[site][2], "beta": b,
                 "se": se, "p": p})
G = pd.DataFrame(rows)
st = api(f"gwascat_study_{GALL['UKB'][0]}.json")
G["note"] = G.cohort.map({"UKB": st["initial_sample_size"], "FinnGen": "FinnGen R12 K11_CHOLELITH"})
write_tsv(G, "gallstone_effects.tsv")

# ---------------------------------------------------------------- Open Targets credible sets containing rs11239528
GALL_RX = re.compile(r"cholelith|gallstone|gall stone|\bK80\b|574", re.I)
BA_RX = re.compile(r"sulfate|sulphate", re.I)
TMAVA_RX = re.compile(r"aminovalerate", re.I)
CHOL_RX = re.compile(r"^(total|HDL|LDL) cholesterol\b", re.I)  # blood cholesterol GWAS, for the colocalisation table only


def pval(m, e):
    return float(m) * 10.0 ** int(e) if m is not None and e is not None else float("nan")


def kind(study):
    t = study.get("traitFromSource") or ""
    tgt = (study.get("target") or {}).get("approvedSymbol") or ""
    if study["studyType"] == "pqtl" and study.get("projectId") == "UKB_PPP_EUR":
        return "ukbppp_pqtl"
    if study["studyType"] == "gwas" and GALL_RX.search(t):
        return "gallstone"
    if study["studyType"] == "gwas" and BA_RX.search(t) and re.search(r"cholate|cholic", t, re.I):
        return "bile_acid_sulfate"
    if study["studyType"] == "gwas" and TMAVA_RX.search(t):
        return "tmava"
    if study["studyType"] != "gwas" and tgt in ("WASHC2C", "MARCHF8"):
        return f"qtl_{tgt}"
    return ""


v = api(f"ot_variant_{OT_VARIANT}.json")
rows = []
for r in v["rows"]:
    s = r["study"]
    k = kind(s)
    if not k:
        continue
    q = ((r.get("locus") or {}).get("rows") or [{}])[0]
    rows.append({"kind": k, "studyLocusId": r["studyLocusId"], "studyId": s["id"], "studyType": s["studyType"],
                 "projectId": s.get("projectId"), "trait": s.get("traitFromSource"),
                 "target": (s.get("target") or {}).get("approvedSymbol"),
                 "biosample": (s.get("biosample") or {}).get("biosampleName"), "author": s.get("publicationFirstAuthor"),
                 "n": s.get("nSamples"), "n_cases": s.get("nCases"), "lead": r["variant"]["id"],
                 "lead_rs": ",".join(r["variant"].get("rsIds") or []), "lead_beta": r.get("beta"),
                 "lead_se": r.get("standardError"), "lead_p": pval(r.get("pValueMantissa"), r.get("pValueExponent")),
                 "var_pip": q.get("posteriorProbability"), "var_beta": q.get("beta"), "var_se": q.get("standardError"),
                 "var_p": pval(q.get("pValueMantissa"), q.get("pValueExponent"))})
C = pd.DataFrame(rows).sort_values(["kind", "target", "trait", "studyLocusId"], na_position="first").reset_index(drop=True)
write_tsv(C, "ot_credible_sets.tsv")
print(C.kind.value_counts().to_string())

# ---------------------------------------------------------------- colocalisation of the protein credible sets
pq = C[C.kind == "ukbppp_pqtl"]
rows = []
for _, p in pq.iterrows():
    c = api(f"ot_coloc_{p.studyLocusId}.json")
    for r in c["rows"]:
        o = r["otherStudyLocus"]
        k = kind(o["study"])
        if not k and o["study"]["studyType"] == "gwas" and CHOL_RX.search(o["study"].get("traitFromSource") or ""):
            k = "cholesterol"
        if not k or k == "ukbppp_pqtl":
            continue
        rows.append({"protein": p.target, "self_studyLocusId": p.studyLocusId, "kind": k,
                     "method": r["colocalisationMethod"], "h3": r["h3"], "h4": r["h4"], "clpp": r["clpp"],
                     "other_studyLocusId": o["studyLocusId"], "other_study": o["study"]["id"],
                     "other_type": o["study"]["studyType"], "other_project": o["study"].get("projectId"),
                     "other_trait": o["study"].get("traitFromSource"),
                     "other_target": (o["study"].get("target") or {}).get("approvedSymbol"),
                     "other_biosample": (o["study"].get("biosample") or {}).get("biosampleName"),
                     "other_author": o["study"].get("publicationFirstAuthor"),
                     "other_lead_rs": ",".join(o["variant"].get("rsIds") or []), "other_beta": o.get("beta"),
                     "other_p": pval(o.get("pValueMantissa"), o.get("pValueExponent"))})
K = pd.DataFrame(rows).sort_values(["protein", "kind", "other_study", "other_studyLocusId"]).reset_index(drop=True)
write_tsv(K, "coloc.tsv")
print(K.groupby(["protein", "kind"]).h4.agg(["count", "max", "min"]).to_string())

# ---------------------------------------------------------------- GTEx v10 eQTLs
rows = []
for g in GTEX_GENES:
    for t in GTEX_TISSUES:
        r = api(f"gtex_v10_{g}_{t}.json")
        if r["nes"] is None:
            raise RuntimeError(f"GTEx returned no effect for {g} in {t}")
        rows.append({"gene": g, "tissue": t, "nes": r["nes"], "se": r["error"], "p": r["pValue"],
                     "p_threshold": r["pValueThreshold"], "maf": r["maf"],
                     "n": r["homoRefCount"] + r["hetCount"] + r["homoAltCount"]})
write_tsv(pd.DataFrame(rows), "gtex_eqtl.tsv")

# ---------------------------------------------------------------- rs2291428: MARCHF8 missense variant on the haplotype
vep = api("ensembl_vep_rs2291428.json")
tc = vep["canonical_marchf8"]
if len(tc) != 1 or "missense_variant" not in tc[0]["consequence_terms"]:
    raise RuntimeError(f"rs2291428: expected one canonical MARCHF8 missense consequence, got {tc}")
ld = api("ensembl_ld_rs11239528_rs2291428_EUR.json")
if len(ld) != 1:
    raise RuntimeError(f"rs11239528-rs2291428: expected one LD row, got {ld}")
write_tsv(pd.DataFrame([{"rsid": vep["id"], "transcript": tc[0]["transcript_id"],
                         "consequence": ",".join(tc[0]["consequence_terms"]), "amino_acids": tc[0]["amino_acids"],
                         "protein_start": int(tc[0]["protein_start"]), "ld_with": "rs11239528",
                         "ld_population": ld[0]["population_name"], "r2": float(ld[0]["r2"]),
                         "d_prime": float(ld[0]["d_prime"]),
                         "ensembl_release": api("ensembl_info_data.json")["releases"][0]}]), "haplotype_variant.tsv")
print("02_tables.py done")
