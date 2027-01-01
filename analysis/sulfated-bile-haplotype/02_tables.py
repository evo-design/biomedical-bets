"""Tables from the fetched summary statistics and API records.

Outputs (results/):
  protein_effects.tsv    effect of the named allele at each of the three sites on 22 plasma proteins (Loya et al.)
  gallstone_effects.tsv  gallstone disease log-odds at each site (UK Biobank WGS, FinnGen R12)
  ot_credible_sets.tsv   Open Targets credible sets that contain rs11656408: sulfated chenodeoxycholate conjugates,
                         UKB-PPP proteins, and QTLs of TMIGD1 and BLMH
  coloc.tsv              colocalisation rows of the sulfated bile acid credible sets and of the UKB-PPP EPCAM and GPA33
                         credible sets at 17q11.2 with TMIGD1 and BLMH QTLs, UKB-PPP proteins, and each other
  gtex_eqtl.tsv          GTEx v8 effect of rs11656408-G on BLMH (six tissues) and TMIGD1 (four tissues)
  gtex_significant.tsv   every significant GTEx v8 single-tissue eQTL of rs11656408
"""
import glob
import json
import re
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (API, BA_GWASCAT, BA_OT_ONLY, DL, GALL, GTEX_GENES, GTEX_PAIRS, LOYA, MODULE, OT_VARIANT, OTHER_EPI, OTHERS, SITES,  # noqa: E402
                    api, load_site_file, site_effect, write_tsv)

GROUP = {**{p: "module" for p in MODULE}, **{p: "other" for p in OTHER_EPI}, "BLMH": "blmh"}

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
    rows.append({"cohort": "UKB", "site": site, "beta": b, "se": se, "p": p})
d = load_site_file(DL / "gallstones" / "FinnGen_R12_K11_CHOLELITH.tsv")
for site in SITES:
    b, se, p = site_effect(d, site, chrom_col="chrom", pos_col="pos", ea_col="alt", oa_col="ref", b_col="beta",
                           se_col="sebeta", p_col="pval")
    rows.append({"cohort": "FinnGen", "site": site, "beta": b, "se": se, "p": p})
write_tsv(pd.DataFrame(rows), "gallstone_effects.tsv")


# ---------------------------------------------------------------- Open Targets
# The GraphQL API serves only the current Open Targets release, and later releases change colocalisation values and
# pair counts. The page's values are from release 26.09, so stop if the cached API records come from another release.
OT_RELEASE = ("26", "09")
_dv = api("ot_meta.json")["meta"]["dataVersion"]
if (_dv["year"], _dv["month"]) != OT_RELEASE:
    raise RuntimeError(f"Open Targets release {_dv['year']}.{_dv['month']} in the cached API records; the page values "
                       f"are from release {'.'.join(OT_RELEASE)}. Restore the 26.09 records or rerun and update the page.")


def pval(m, e):
    return float(m) * 10.0 ** int(e) if m is not None and e is not None else float("nan")


def kind(study):
    t = (study.get("traitFromSource") or "").lower()
    tgt = (study.get("target") or {}).get("approvedSymbol") or ""
    if study["studyType"] == "pqtl" and study.get("projectId") == "UKB_PPP_EUR":
        return "ukbppp_pqtl"
    if study["studyType"] == "gwas" and "sulfate" in t and "chenodeoxychol" in t:
        return "cdca_sulfate"
    if study["studyType"] == "gwas" and "sulfate" in t and ("cholic" in t or "cholate" in t):
        return "other_ba_sulfate"
    if study["studyType"] != "gwas" and tgt in ("TMIGD1", "BLMH"):
        return f"qtl_{tgt}"
    return ""


def fluid(trait):
    t = trait.lower()
    return "urine" if t.startswith("urine") else "plasma"


def acid(trait):
    t = trait.lower()
    return "GCDCA-3S" if "glyco" in t else "TCDCA-3S" if "tauro" in t else "other"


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
                 "n": s.get("nSamples"), "lead": r["variant"]["id"], "lead_rs": ",".join(r["variant"].get("rsIds") or []),
                 "lead_beta": r.get("beta"), "lead_se": r.get("standardError"),
                 "lead_p": pval(r.get("pValueMantissa"), r.get("pValueExponent")),
                 "var_pip": q.get("posteriorProbability"), "var_beta": q.get("beta"), "var_se": q.get("standardError"),
                 "var_p": pval(q.get("pValueMantissa"), q.get("pValueExponent"))})
C = pd.DataFrame(rows).sort_values(["kind", "target", "trait", "studyLocusId"], na_position="first").reset_index(drop=True)
# effect of rs11656408-G on each sulfated bile acid: the Open Targets harmonised beta (the lead's when rs11656408 is the
# lead, else its own row in the credible set), with the P value of rs11656408 from the GWAS Catalog harmonised file
# where one exists (Open Targets omits it for non-lead variants) and the standard error from beta and P
ba = C.kind == "cdca_sulfate"
for col in ("g_beta", "g_se", "g_p", "gc_beta", "gc_se", "gc_p"):
    C[col] = float("nan")
C["g_source"] = ""
for i in C.index[ba]:
    r = C.loc[i]
    is_lead = r.lead_rs == "rs11656408"
    b = r.lead_beta if is_lead else r.var_beta
    if pd.isna(b):
        raise RuntimeError(f"no Open Targets effect of rs11656408 for {r.studyId}")
    if r.studyId in BA_GWASCAT:
        _, fl, ac = BA_GWASCAT[r.studyId]
        trait = api(f"gwascat_study_{r.studyId}.json")["disease_trait"]
        if (fluid(trait), acid(trait)) != (fl, ac) or (fluid(r.trait), acid(r.trait)) != (fl, ac):
            raise RuntimeError(f"{r.studyId}: '{trait}' / '{r.trait}' is not {fl} {ac}")
        gb, gse, gp = site_effect(load_site_file(DL / "bile_acids" / f"{r.studyId}.tsv"), "17q11.2")
        if (gb > 0) != (b > 0):
            raise RuntimeError(f"{r.studyId}: GWAS Catalog and Open Targets disagree on the sign")
        p, src = gp, "Open Targets beta; P from GWAS Catalog file; SE from beta and P"
        se = abs(b) / norm.isf(p / 2)
        C.loc[i, ["gc_beta", "gc_se", "gc_p"]] = [gb, gse, gp]
    elif r.studyId in BA_OT_ONLY and is_lead:
        se, p, src = r.lead_se, r.lead_p, "Open Targets lead (rs11656408)"
    else:
        raise RuntimeError(f"no source of the rs11656408 effect for {r.studyId}")
    C.loc[i, ["g_beta", "g_se", "g_p", "g_source"]] = [b, se, p, src]
if set(C.loc[ba, "studyId"]) != set(BA_GWASCAT) | set(BA_OT_ONLY):
    raise RuntimeError(f"unexpected sulfated bile acid studies: {sorted(C.loc[ba, 'studyId'])}")
C["fluid"] = [fluid(t) if k == "cdca_sulfate" else "" for t, k in zip(C.trait.fillna(""), C.kind)]
C["acid"] = [acid(t) if k == "cdca_sulfate" else "" for t, k in zip(C.trait.fillna(""), C.kind)]
write_tsv(C, "ot_credible_sets.tsv")
print(C.kind.value_counts().to_string())

# colocalisation rows
selfs = {r.studyLocusId: (r.kind, r.trait, r.target) for r in C.itertuples() if r.kind == "cdca_sulfate"}
for prot in ("EPCAM", "GPA33"):
    st = api(f"ot_study_{prot}.json")["study"]
    loc = [c for c in st["credibleSets"]["rows"] if c["variant"]["id"].startswith("17_")
           and 29_800_000 <= int(c["variant"]["id"].split("_")[1]) <= 30_800_000]
    c0 = min(loc, key=lambda c: (c["pValueExponent"], c["pValueMantissa"]))
    selfs[c0["studyLocusId"]] = ("ukbppp_pqtl", f"{prot} (UKB-PPP, lead {','.join(c0['variant']['rsIds'])})", prot)
rows = []
for sl, (sk, strait, stgt) in sorted(selfs.items()):
    c = api(f"ot_coloc_{sl}.json")
    for r in c["rows"]:
        o = r["otherStudyLocus"]
        k = kind(o["study"])
        if not k:
            continue
        rows.append({"self_studyLocusId": sl, "self_kind": sk, "self_trait": strait, "self_target": stgt,
                     "self_fluid": fluid(strait) if sk == "cdca_sulfate" else "",
                     "self_acid": acid(strait) if sk == "cdca_sulfate" else "",
                     "kind": k, "method": r["colocalisationMethod"], "h3": r["h3"], "h4": r["h4"], "clpp": r["clpp"],
                     "beta_ratio_sign": r["betaRatioSignAverage"], "other_studyLocusId": o["studyLocusId"],
                     "other_study": o["study"]["id"], "other_type": o["study"]["studyType"],
                     "other_project": o["study"].get("projectId"), "other_trait": o["study"].get("traitFromSource"),
                     "other_target": (o["study"].get("target") or {}).get("approvedSymbol"),
                     "other_biosample": (o["study"].get("biosample") or {}).get("biosampleName"),
                     "other_lead_rs": ",".join(o["variant"].get("rsIds") or []), "other_beta": o.get("beta"),
                     "other_p": pval(o.get("pValueMantissa"), o.get("pValueExponent"))})
K = pd.DataFrame(rows).sort_values(["self_kind", "self_trait", "kind", "other_study", "other_studyLocusId"])
write_tsv(K.reset_index(drop=True), "coloc.tsv")
print(K.groupby(["self_trait", "kind"]).h4.agg(["count", "max"]).to_string())

# ---------------------------------------------------------------- GTEx v8
rows = []
for g, t in GTEX_PAIRS:
    r = api(f"gtex_v8_{g}_{t}.json")
    if r["nes"] is None:
        raise RuntimeError(f"GTEx returned no effect for {g} in {t}")
    rows.append({"gene": g, "tissue": t, "nes": r["nes"], "se": r["error"], "p": r["pValue"],
                 "p_threshold": r["pValueThreshold"], "maf": r["maf"],
                 "n": r["homoRefCount"] + r["hetCount"] + r["homoAltCount"]})
write_tsv(pd.DataFrame(rows), "gtex_eqtl.tsv")
s = api("gtex_v8_singletissue.json")["data"]
S = pd.DataFrame([{"gene": r["geneSymbol"], "tissue": r["tissueSiteDetailId"], "nes": r["nes"], "p": r["pValue"]}
                  for r in s]).sort_values(["gene", "tissue"])
write_tsv(S, "gtex_significant.tsv")
# gene positions (GENCODE v26, from the GTEx portal) for the locus schematic and the distances on the page
gp = []
for gname in GTEX_GENES:
    r = [x for x in api(f"gtex_gene_{gname}.json")["data"] if x["geneSymbol"] == gname][0]
    gp.append({"gene": gname, "start": int(r["start"]), "end": int(r["end"]), "strand": r["strand"]})
write_tsv(pd.DataFrame(gp), "gene_positions.tsv")
print("02_tables.py done")
