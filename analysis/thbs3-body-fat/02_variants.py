#!/usr/bin/env python3
"""Allelic series: is the THBS3 burden signal carried by many independent loss-of-function alleles?

For each trait in common.VA_TRAITS, the Genebass single-variant results are joined to the high-confidence LOFTEE
pLoF variants of THBS3 (variant QC) whose annotation is on the canonical transcript (common.CANON_TX); variants that
are pLoF only on another transcript model are left out, because the residues are those of the canonical protein.
Per-variant SE comes from |beta| / |z|. We pool the variants by inverse-
variance weighting, repeat without the variant with the smallest P (leave-top-variant-out) and without each variant
in turn (leave-one-out; the worst case is the drop that moves the pooled z-score furthest toward zero), and count variants
with at least 3 alleles whose single-variant P < 0.05 in the pooled direction or against it. Single-allele variants
within 10 bp of each other with identical statistics are one carrier's compound allele and are counted once.
Writes results/variants.tsv (one row per variant and trait) and results/variants.json.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import CANON_TX, GB, GENE, RES, VA_TRAITS, ivw, load_json, protein_pos

RES.mkdir(exist_ok=True)
vq = pd.DataFrame(load_json(GB / f"vqc_{GENE}.json"))
hc = vq[vq.lof == "HC"][["variant_id", "consequence", "hgvsp", "hgvsc", "allele_count", "allele_frequency"]].copy()
on_canon = hc.hgvsc.fillna("").str.startswith(CANON_TX + ".")
noncanon = hc[~on_canon]
lof = hc[on_canon].copy()
if lof.empty:
    raise RuntimeError(f"no high-confidence pLoF variants annotated on {CANON_TX}")
lof["residue"] = [protein_pos(p, c) for p, c in zip(lof.hgvsp, lof.hgvsc)]
lof["protein_change"] = lof.hgvsp.fillna("").str.split(":").str[-1]
print(f"high-confidence pLoF variants: {len(hc)}; on {CANON_TX}: {len(lof)}; pLoF only on another transcript model "
      f"(left out): {', '.join(noncanon.variant_id + ' ' + noncanon.hgvsc.fillna(''))}")

out, tabs = {"n_hc_lof_variants_qc": int(len(hc)), "n_hc_lof_variants_canonical": int(len(lof)),
             "hc_lof_noncanonical_left_out": sorted(noncanon.variant_id)}, []
for key, a in VA_TRAITS.items():
    va = pd.DataFrame(load_json(GB / f"va_{GENE}_{a}.json"))
    v = lof.merge(va, on="variant_id", how="inner")
    n_joined, ac_joined = len(v), float(v.AC.sum())
    v = v[v.Pvalue > 0].copy()
    v["z"] = np.sign(v.BETA) * stats.norm.isf(v.Pvalue / 2)
    v["se"] = np.abs(v.BETA) / np.abs(v.z).replace(0, np.nan)
    ok = v.dropna(subset=["se"])
    ok = ok[ok.se > 0].copy()
    # variants within 10 bp of each other with one allele each and identical statistics are one carrier's compound
    # allele (two calls on the same haplotype); count each such cluster once, keeping the first variant by position
    ok["pos"] = ok.variant_id.str.split("-").str[1].astype(int)
    ok = ok.sort_values(["pos", "variant_id"])
    drop = []
    for _, g in ok[ok.AC == 1].groupby(["BETA", "se", "Pvalue"]):
        if len(g) > 1 and g.pos.max() - g.pos.min() <= 10:
            drop += list(g.variant_id.iloc[1:])
    ok = ok[~ok.variant_id.isin(drop)].copy()
    b, se = ivw(ok.BETA, ok.se)
    top = ok.sort_values(["Pvalue", "variant_id"]).iloc[0]
    rest = ok[ok.variant_id != top.variant_id]
    br, ser = ivw(rest.BETA, rest.se)
    # leave-one-out over every variant: the single drop that moves the pooled z-score furthest toward zero
    loo = []
    for vid in ok.variant_id:
        rr = ok[ok.variant_id != vid]
        bb, ss = ivw(rr.BETA, rr.se)
        loo.append((float(bb / ss * np.sign(b)), str(vid)))
    worst_signed, worst_id = min(loo)
    wv = ok[ok.variant_id == worst_id].iloc[0]
    wts = 1 / ok.se ** 2
    ac3 = ok[ok.AC >= 3]
    same = int(((np.sign(ac3.BETA) == np.sign(b)) & (ac3.Pvalue < 0.05)).sum())
    opp = int(((np.sign(ac3.BETA) != np.sign(b)) & (ac3.Pvalue < 0.05)).sum())
    out[key] = dict(analysis_id=a, n_variants_joined=n_joined, allele_count_joined=ac_joined,
                    n_same_carrier_removed=len(drop), same_carrier_removed=sorted(drop),
                    n_variants_pooled=int(len(ok)), ivw_beta=b, ivw_z=b / se,
                    top_variant=str(top.variant_id), top_protein_change=str(top.protein_change), top_ac=float(top.AC),
                    top_z=float(top.z), top_share_chi2=float(top.z ** 2 / (ok.z ** 2).sum()),
                    lto_n_variants=int(len(rest)), lto_beta=br, lto_z=br / ser,
                    lto_p_one_sided=float(stats.norm.sf(br / ser * np.sign(b))),
                    loo_worst_z=worst_signed * float(np.sign(b)), loo_worst_variant=worst_id,
                    loo_worst_protein_change=str(wv.protein_change), loo_worst_ac=float(wv.AC),
                    loo_worst_share_ivw_numerator=float(wv.BETA / wv.se ** 2 / (wts * ok.BETA).sum()),
                    loo_worst_is_top=bool(worst_id == str(top.variant_id)),
                    n_ac3=int(len(ac3)), n_ac3_same_p05=same, n_ac3_opposite_p05=opp,
                    n_same_sign_ac2=int((np.sign(ok[ok.AC >= 2].BETA) == np.sign(b)).sum()),
                    n_ac2=int((ok.AC >= 2).sum()))
    t = ok[["variant_id", "consequence", "protein_change", "residue", "AC", "AF", "BETA", "se", "z", "Pvalue"]].copy()
    t.insert(0, "trait", key)
    tabs.append(t)
    d = out[key]
    print(f"{key}: {d['n_variants_pooled']} variants, IVW z {d['ivw_z']:.2f}; top {d['top_protein_change'] or d['top_variant']} "
          f"(AC {d['top_ac']:.0f}, share {d['top_share_chi2']:.2f}); leave-top-out z {d['lto_z']:.2f}; "
          f"worst leave-one-out {d['loo_worst_protein_change']} z {d['loo_worst_z']:.2f}; "
          f"AC>=3: {d['n_ac3']}, same P<0.05 {same}, opposite {opp}")
pd.concat(tabs).sort_values(["trait", "residue", "variant_id"]).to_csv(RES / "variants.tsv", sep="\t", index=False,
                                                                       float_format="%.6g")
json.dump(out, open(RES / "variants.json", "w"), indent=1, sort_keys=True)
