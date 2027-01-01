#!/usr/bin/env python3
"""UK Biobank exomes (Genebass): UGGT2 burden results and the allelic series behind them.

Outputs (results/):
  burden_rows.tsv      gene-burden rows (pLoF, missense|LC, synonymous) for the height and body-size traits shown on
                       the page
  plof_variants.tsv    LOFTEE high-confidence pLoF variants with their standing-height results; protein_pos from
                       HGVSp, and residue_plot, which also places each splice-site variant at the coding residue next
                       to it (canonical transcript, cached Ensembl lookup)
  allelic_series.json  pLoF call count and distinct-variant count, summed allele count and frequency, the top variant (by allele count) and its
                       share, counts by direction, Stouffer z weighted by sqrt(allele count) for all variants and
                       leaving the top one out, inverse-variance-weighted (IVW) effects (all, top variant only, the
                       rest), IVW of rare synonymous variants (negative control), and the PheWAS count below the
                       exome-wide threshold
Same-carrier calls: two pLoF calls within SAME_CARRIER_BP whose rounded allele counts match and whose height effect
and P value agree to within 1% are taken to be one variant in the same people (a complex change written as two
calls); the later call is flagged and left out of every pooled value (counts by direction, summed allele counts,
Stouffer, IVW), while plof_variants.tsv keeps both with the flag.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import DL, RES, MAX_AF, TOP, CANONICAL, z_from_p, ivw

RES.mkdir(exist_ok=True)
G = DL / "genebass"
THRESH = 6.7e-7   # Genebass exome-wide burden threshold
SAME_CARRIER_BP = 50
SAME_CARRIER_RTOL = 1e-2

TRAITS = {  # analysis id -> label
    "continuous-50-both_sexes--irnt": "Standing height",
    "continuous-height_male_custom-males--custom": "Standing height, men",
    "continuous-height_female_custom-females--custom": "Standing height, women",
    "continuous-20015-both_sexes--irnt": "Sitting height",
    "continuous-1697-both_sexes--": "Comparative height at age 10",
    "continuous-21002-both_sexes--irnt": "Weight",
    "continuous-weightadjheight_custom-both_sexes--custom": "Weight adjusted for height",
    "continuous-21001-both_sexes--irnt": "Body mass index",
}
rows, n_sig = [], {}
for bs in ("pLoF", "missense_LC", "synonymous"):
    pw = pd.DataFrame(json.load(open(G / f"phewas_{bs}.json"))["phewas"])
    pw["aid"] = (pw.trait_type + "-" + pw.phenocode.astype(str) + "-" + pw.pheno_sex + "-" + pw.coding.astype(str)
                 + "-" + pw.modifier.astype(str))
    if bs == "pLoF":
        sig = pw[(pw.Pvalue_Burden < THRESH)]
        n_sig = {"n_tests": int(len(pw)), "n_sig_all": int(len(sig)), "sig": sorted(sig.aid)}
    for aid, lab in TRAITS.items():
        s = pw[pw.aid == aid]
        if len(s) != 1:
            raise RuntimeError(f"expected one {bs} row for {aid}, found {len(s)}")
        r = s.iloc[0]
        rows.append(dict(burden_set=bs, analysis=aid, trait=lab, BETA_Burden=r.BETA_Burden, P_Burden=r.Pvalue_Burden,
                         P_SKATO=r.Pvalue, total_variants=int(r.total_variants),
                         z_burden=float(z_from_p(r.BETA_Burden, r.Pvalue_Burden))))
bur = pd.DataFrame(rows).sort_values(["burden_set", "analysis"])
bur.to_csv(RES / "burden_rows.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- allelic series, standing height
vq = pd.DataFrame(json.load(open(G / "variant_qc.json")))
va = pd.DataFrame(json.load(open(G / "variants_height.json")))
m = va.merge(vq[["variant_id", "consequence", "hgvsp", "lof", "lof_flags"]], on="variant_id", how="left")
if m.consequence.isna().any():
    raise RuntimeError("variants without QC annotation")
hc = m[m.lof == "HC"].copy()
if (hc.AF >= MAX_AF).any():
    raise RuntimeError("unexpected common pLoF variant")
hc["z"] = z_from_p(hc.BETA, hc.Pvalue)
hc["pos"] = hc.variant_id.str.split("-").str[1].astype(int)
bypos = hc.sort_values(["pos", "variant_id"]).reset_index(drop=True)
hc["same_carrier_as"] = ""
for i in range(len(bypos)):
    a = bypos.iloc[i]
    for j in range(i + 1, len(bypos)):
        b = bypos.iloc[j]
        if b.pos - a.pos > SAME_CARRIER_BP:
            break
        if (round(a.AC) == round(b.AC) and abs(a.BETA - b.BETA) <= SAME_CARRIER_RTOL * abs(a.BETA)
                and abs(a.Pvalue - b.Pvalue) <= SAME_CARRIER_RTOL * a.Pvalue
                and not hc.loc[hc.variant_id == a.variant_id, "same_carrier_as"].iloc[0]):
            hc.loc[hc.variant_id == b.variant_id, "same_carrier_as"] = a.variant_id
            print(f"same-carrier calls: {b.variant_id} counted with {a.variant_id}")
n_calls = len(hc)
same = hc[hc.same_carrier_as != ""][["variant_id", "same_carrier_as", "hgvsp", "AC", "BETA", "Pvalue"]]
calls = hc.copy()
hc = hc[hc.same_carrier_as == ""].copy()
hc = hc.sort_values(["AC", "variant_id"], ascending=[False, True])
top = hc.iloc[0]
if top.variant_id != TOP:
    raise RuntimeError(f"top variant by allele count is {top.variant_id}, expected {TOP}")
rest = hc.iloc[1:]


def stouffer(df):
    """Stouffer z weighted by sqrt(allele count)."""
    w = np.sqrt(df.AC)
    return float((w * df.z).sum() / np.sqrt((w ** 2).sum()))


def ivw_sub(df):
    d = df[(df.Pvalue < 1) & (df.BETA != 0)]
    se = (d.BETA / d.z).abs()
    b, s, z, p = ivw(d.BETA, se)
    return {"n": int(len(d)), "beta": b, "se": s, "z": z, "ci": [b - 1.959964 * s, b + 1.959964 * s]}


out = {"phewas": n_sig}
z_all, z_lto = stouffer(hc), stouffer(rest)
top_se = abs(top.BETA / top.z)
out["height"] = {
    "n_hc": int(n_calls), "n_distinct": int(len(hc)), "n_same_carrier": int(len(same)),
    "same_carrier": [{"variant_id": r.variant_id, "with": r.same_carrier_as, "hgvsp": r.hgvsp, "ac": float(r.AC),
                      "beta": float(r.BETA), "p": float(r.Pvalue)} for r in same.itertuples()],
    "same_carrier_bp": SAME_CARRIER_BP,
    "sum_ac": float(hc.AC.sum()), "sum_af": float(hc.AF.sum()),
    "top_variant": top.variant_id, "top_hgvsp": top.hgvsp, "top_consequence": top.consequence,
    "top_lof_flags": top.lof_flags, "top_ac": float(top.AC), "top_af": float(top.AF),
    "top_ac_share": float(top.AC / hc.AC.sum()),
    "top_beta": float(top.BETA), "top_se": float(top_se), "top_p": float(top.Pvalue),
    "top_ci": [float(top.BETA - 1.959964 * top_se), float(top.BETA + 1.959964 * top_se)],
    "n_rest": int(len(rest)), "rest_sum_ac": float(rest.AC.sum()),
    "n_p05_same": int(((hc.BETA > 0) & (hc.Pvalue < 0.05)).sum()),
    "n_p05_opposite": int(((hc.BETA < 0) & (hc.Pvalue < 0.05)).sum()),
    "stouffer_all": {"z": z_all, "p_onesided": float(stats.norm.sf(z_all))},
    "stouffer_lto": {"z": z_lto, "p_onesided": float(stats.norm.sf(z_lto))},
    "ivw_all": ivw_sub(hc), "ivw_rest": ivw_sub(rest),
}
syn = m[(m.consequence == "synonymous_variant") & (m.AF < MAX_AF)].copy()
syn["z"] = z_from_p(syn.BETA, syn.Pvalue)
out["height"]["synonymous"] = ivw_sub(syn)
t = calls[["variant_id", "hgvsp", "consequence", "lof_flags", "AC", "AF", "BETA", "Pvalue", "z", "same_carrier_as"]].copy()
t["protein_pos"] = t.hgvsp.str.extract(r"p\.[A-Za-z]{3}(\d+)")[0].astype(float)


def coding_bases():
    """Genomic positions of the canonical coding sequence in transcript order (Ensembl lookup with exons)."""
    g = json.load(open(DL / "ensembl" / "gene_UGGT2.json"))
    tx = [x for x in g["Transcript"] if x["id"] == CANONICAL][0]
    lo, hi = tx["Translation"]["start"], tx["Translation"]["end"]
    ex = sorted(tx["Exon"], key=lambda e: e["start"], reverse=tx["strand"] == -1)
    cds = []
    for e in ex:
        a, b = max(e["start"], lo), min(e["end"], hi)
        if a <= b:
            cds += list(range(b, a - 1, -1)) if tx["strand"] == -1 else list(range(a, b + 1))
    if len(cds) != 3 * (tx["Translation"]["length"] + 1):
        raise RuntimeError("coding sequence length does not match the protein length plus a stop codon")
    return np.array(cds)


def nearest_residue(variant_id, cds):
    """Residue of the coding base nearest to the bases a variant changes (used for splice-site variants)."""
    _, p_, ref_, alt_ = variant_id.split("-")
    p_ = int(p_)
    first = p_ + 1 if len(ref_) > len(alt_) else p_   # a deletion changes the bases after its anchor base
    last = p_ + len(ref_) - 1
    d = np.minimum(np.abs(cds - first), np.abs(cds - last))
    return int(np.argmin(d)) // 3 + 1


cds = coding_bases()
t["residue_plot"] = t.protein_pos
spl = t.protein_pos.isna()
if not t.consequence[spl].str.contains("splice").all():
    raise RuntimeError("variants without a residue position that are not splice-site variants")
t.loc[spl, "residue_plot"] = [float(nearest_residue(v, cds)) for v in t.variant_id[spl]]
chk = t[(t.consequence == "stop_gained") & (t.variant_id.str.count(r"-[ACGT]-[ACGT]$") == 1)]   # single-base stop-gains
chk_res = [nearest_residue(v, cds) for v in chk.variant_id]
if not (np.array(chk_res) == chk.protein_pos.to_numpy()).all():
    raise RuntimeError("coding-sequence mapping does not reproduce the stop-gain residues")
t.sort_values("variant_id").to_csv(RES / "plof_variants.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(out, open(RES / "allelic_series.json", "w"), indent=1, sort_keys=True)
print(bur[["burden_set", "trait", "BETA_Burden", "P_Burden", "z_burden"]].to_string(index=False))
print(json.dumps(out, indent=1, sort_keys=True, default=str))
