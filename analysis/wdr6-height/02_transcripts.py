#!/usr/bin/env python3
"""What the UK Biobank and FinnGen 'loss-of-function' alleles do to the main WDR6 transcript, and what FinnGen shows.

Outputs (results/):
  ukb_plof_mane.tsv     each UK Biobank high-confidence pLoF variant with its consequence on the MANE Select transcript
  finngen_lof.tsv       FinnGen's two WDR6 LoF-list variants: height results and consequences on every transcript
  finngen_variants.tsv  rare (AF < 1%) FinnGen variants with their MANE consequence and height results
  transcripts.json      counts and IVW summaries (UK Biobank variants that truncate MANE; FinnGen LoF-list and missense)
  impc_size.json        IMPC size results for the Wdr6 knockout that were analysed (status Successful), so that the
                        numbers step reads results/ only
"""
import json

import pandas as pd
from scipy import stats

from common import DL, RES, MANE, FG_LOF, MAX_AF, ivw

RES.mkdir(exist_ok=True)
LOF_TERMS = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}


def vep(tag):
    """variant id -> list of WDR6 transcript consequences."""
    out = {}
    for f in sorted((DL / "ensembl").glob(f"vep_{tag}_*.json")):
        for o in json.load(open(f)):
            out[o["id"]] = [t for t in o.get("transcript_consequences", []) if t.get("gene_symbol") == "WDR6"]
    if not out:
        raise RuntimeError(f"no VEP responses for {tag}")
    return out


def mane(tcs):
    t = [x for x in tcs if x["transcript_id"] == MANE]
    if len(t) != 1:
        return "not_overlapping", ""
    t = t[0]
    return ",".join(t["consequence_terms"]), (t.get("amino_acids", "") + str(t.get("protein_start", ""))) if t.get("protein_start") else ""


# ---------------------------------------------------------------- UK Biobank pLoF on MANE
pv = pd.read_csv(RES / "plof_variants.tsv", sep="\t")
v = vep("ukb_plof")
missing = set(pv.variant_id) - set(v)
if missing:
    raise RuntimeError(f"VEP missing for {missing}")
pv["mane_csq"], pv["mane_aa"] = zip(*[mane(v[x]) for x in pv.variant_id])
pv["mane_lof"] = pv.mane_csq.apply(lambda c: bool(set(c.split(",")) & LOF_TERMS))
pv.sort_values("variant_id").to_csv(RES / "ukb_plof_mane.tsv", sep="\t", index=False, float_format="%.6g")
res = {"ukb_n_plof": int(len(pv)), "ukb_n_mane_lof": int(pv.mane_lof.sum()),
       "ukb_not_mane_lof": pv.loc[~pv.mane_lof, ["variant_id", "hgvsp", "mane_csq", "AC"]].to_dict("records")}
for trait in ("height", "trunk_ffm"):
    s = pv[pv.mane_lof & pv[f"beta_{trait}"].notna()]
    b, se, z, p = ivw(s[f"beta_{trait}"], s[f"se_{trait}"])
    res[f"ukb_mane_lof_{trait}"] = dict(n=int(len(s)), beta=b, se=se, z=z, p=p)

# ---------------------------------------------------------------- FinnGen
lof = pd.read_csv(DL / "finngen" / "finngen_R12_lof_variants.txt", sep="\t", header=None, names=["gene", "variants"])
listed = lof.loc[lof.gene == "WDR6", "variants"].iloc[0].replace("chr", "").replace("_", "-").split(",")
if sorted(listed) != sorted(FG_LOF):
    raise RuntimeError(f"FinnGen LoF list for WDR6 changed: {listed}")
fg = pd.read_csv(DL / "finngen" / "HEIGHT_IRN_WDR6.tsv", sep="\t")
fg.columns = [c.lstrip("#") for c in fg.columns]
fg["variant_id"] = fg.chrom.astype(str) + "-" + fg.pos.astype(str) + "-" + fg.ref + "-" + fg.alt
fv = vep("finngen")
rows = []
for x in FG_LOF:
    r = fg[fg.variant_id == x]
    if len(r) != 1:
        raise RuntimeError(f"{x} not in the FinnGen region file")
    r = r.iloc[0]
    tcs = fv[x]
    lof_tx = [f"{t['transcript_id']} ({t.get('biotype')}: {','.join(t['consequence_terms'])})" for t in tcs
              if set(t["consequence_terms"]) & LOF_TERMS]
    pc_csq = sorted({c for t in tcs if t.get("biotype") == "protein_coding" for c in t["consequence_terms"]})
    lof_res = [t.get("protein_start") for t in tcs if set(t["consequence_terms"]) & LOF_TERMS and t.get("protein_start")]
    mc, ma = mane(tcs)
    rows.append(dict(variant_id=x, rsids=r.rsids, af=r.af_alt, beta=r.beta, se=r.sebeta, p=r.pval, mane_csq=mc,
                     mane_aa=ma, protein_coding_consequences=";".join(pc_csq), lof_transcripts=";".join(lof_tx),
                     lof_protein_start=lof_res[0] if lof_res else None))
fl = pd.DataFrame(rows)
fl.to_csv(RES / "finngen_lof.tsv", sep="\t", index=False, float_format="%.6g")
b, se, z, p = ivw(fl.beta, fl.se)
res["fg_lof_list"] = dict(n=int(len(fl)), beta=b, se=se, z=z, p=p, combined_af=float(fl.af.sum()),
                          variants=fl[["variant_id", "af", "beta", "se", "p", "mane_csq", "mane_aa", "lof_transcripts",
                                       "lof_protein_start"]].to_dict("records"))

rare = fg[(fg.af_alt < MAX_AF) | (fg.af_alt > 1 - MAX_AF)].copy()
rare["mane_csq"], rare["mane_aa"] = zip(*[mane(fv.get(x, [])) for x in rare.variant_id])
rare = rare[rare.mane_csq.str.contains("missense|stop_gained|frameshift|splice_donor|splice_acceptor|synonymous")]
rare.sort_values("pos")[["variant_id", "rsids", "mane_csq", "mane_aa", "af_alt", "beta", "sebeta", "pval"]].to_csv(
    RES / "finngen_variants.tsv", sep="\t", index=False, float_format="%.6g")
mis = rare[rare.mane_csq.str.contains("missense")]
b, se, z, p = ivw(mis.beta, mis.sebeta)
res["fg_missense"] = dict(n=int(len(mis)), beta=b, se=se, z=z, p=p)
res["fg_mane_truncating_n"] = int(rare.mane_csq.str.contains("stop_gained|frameshift|splice_donor|splice_acceptor").sum())

# power: the UK Biobank per-allele pLoF effect applied to FinnGen's LoF-list standard error
ukb = json.load(open(RES / "allelic_series.json"))["height"]
res["fg_expected_z_if_ukb_effect"] = ukb["ivw_beta"] / res["fg_lof_list"]["se"]   # signed (negative: shorter)
res["fg_lof_list"]["p_vs_ukb_effect"] = float(stats.norm.sf(abs(res["fg_lof_list"]["beta"] - ukb["ivw_beta"])
                                                            / res["fg_lof_list"]["se"]) * 2)
# exon structures of the three transcripts drawn in Fig. 1A
gene = json.load(open(DL / "ensembl" / "gene_WDR6.json"))
struct = {}
for t in gene["Transcript"]:
    if t["id"] in (MANE, "ENST00000420783", "ENST00000489684"):
        struct[t["id"]] = {"biotype": t["biotype"], "exons": sorted([e["start"], e["end"]] for e in t["Exon"]),
                           "protein_length": t["Translation"]["length"] if "Translation" in t else None,
                           "cds": [t["Translation"]["start"], t["Translation"]["end"]] if "Translation" in t else None}
if len(struct) != 3:
    raise RuntimeError("transcript structures missing")
struct["gene"] = [gene["start"], gene["end"]]
struct["genebass_transcript_protein_length"] = [t for t in gene["Transcript"] if t["id"] == "ENST00000395474"][0]["Translation"]["length"]
json.dump(struct, open(RES / "transcript_structure.json", "w"), indent=1, sort_keys=True)
json.dump(res, open(RES / "transcripts.json", "w"), indent=1, sort_keys=True, default=float)
impc = [d for d in json.load(open(DL / "impc" / "wdr6_size.json"))["response"]["docs"] if d.get("status") == "Successful"]
json.dump(impc, open(RES / "impc_size.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1, sort_keys=True, default=float))
