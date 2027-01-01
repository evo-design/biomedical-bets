"""CLSA plasma acisoga and N-acetylisoputreanine (raw GWAS Catalog summary statistics) and the GTEx v8 transverse colon
eQTL for SLC52A1 (eQTL Catalogue) across GRCh38 chr17:4.70-5.40 Mb, aligned on position and alleles.
Writes results/locus.tsv, results/marker_rows.tsv and results/locus_summary.json.
"""
import json

import numpy as np
import pandas as pd

from common import DL, RES, VARIANTS


def gwas(fn):
    d = pd.read_csv(DL / "gwas" / fn, sep="\t", dtype=str)
    for c in ("base_pair_location", "beta", "standard_error", "p_value", "effect_allele_frequency"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["beta", "p_value"])
    return d.rename(columns={"base_pair_location": "pos", "effect_allele": "ea", "other_allele": "oa"})[
        ["pos", "ea", "oa", "beta", "standard_error", "p_value", "effect_allele_frequency", "rsid"]]


aci = gwas("clsa_acisoga.tsv")
nai = gwas("clsa_n_acetylisoputreanine.tsv")
eq = pd.read_csv(DL / "eqtlcat" / "QTD000231_SLC52A1.tsv", sep="\t", dtype=str)
for c in ("position", "beta", "se", "pvalue", "maf"):
    eq[c] = pd.to_numeric(eq[c], errors="coerce")
eq = eq.dropna(subset=["beta", "pvalue"])
eqd = {(int(r.position), r.ref, r.alt): (float(r.beta), float(r.se), float(r.pvalue)) for r in eq.itertuples()}


def align(d, key_ea, key_oa, pos):
    """Return (beta, se, p) of the eQTL row for the GWAS effect allele (eQTL betas are for the alternative allele)."""
    if (pos, key_oa, key_ea) in eqd:          # ref = other allele, alt = effect allele
        return eqd[(pos, key_oa, key_ea)]
    if (pos, key_ea, key_oa) in eqd:
        b, s, p = eqd[(pos, key_ea, key_oa)]
        return -b, s, p
    return None


rows = []
nd = {(int(r.pos), r.ea, r.oa): r for r in nai.itertuples()}
for r in aci.itertuples():
    k = (int(r.pos), r.ea, r.oa)
    e = align(None, r.ea, r.oa, int(r.pos))
    n = nd.get(k)
    if n is None and (int(r.pos), r.oa, r.ea) in nd:
        n0 = nd[(int(r.pos), r.oa, r.ea)]
        n = n0._replace(beta=-n0.beta)
    rows.append(dict(pos=int(r.pos), rsid=r.rsid, effect_allele=r.ea, other_allele=r.oa, eaf=r.effect_allele_frequency,
                     aci_beta=r.beta, aci_se=r.standard_error, aci_p=r.p_value,
                     nai_beta=np.nan if n is None else n.beta, nai_p=np.nan if n is None else n.p_value,
                     eqtl_beta=np.nan if e is None else e[0], eqtl_se=np.nan if e is None else e[1],
                     eqtl_p=np.nan if e is None else e[2]))
loc = pd.DataFrame(rows).sort_values(["pos", "effect_allele", "other_allele"]).reset_index(drop=True)
loc.to_csv(RES / "locus.tsv", sep="\t", index=False, float_format="%.6g")

mk = []
for rs, (ch, pos, ref, alt) in VARIANTS.items():
    r = loc[(loc.pos == pos) & (((loc.effect_allele == alt) & (loc.other_allele == ref)) |
                               ((loc.effect_allele == ref) & (loc.other_allele == alt)))]
    assert len(r) == 1, (rs, len(r))
    r = r.iloc[0]
    s = 1.0 if r.effect_allele == alt else -1.0   # report effects for the alternative allele
    mk.append(dict(rsid=rs, pos=pos, allele=alt, eaf=r.eaf if s > 0 else 1 - r.eaf, aci_beta=s * r.aci_beta,
                   aci_se=r.aci_se, aci_p=r.aci_p, nai_beta=s * r.nai_beta, nai_p=r.nai_p, eqtl_beta=s * r.eqtl_beta,
                   eqtl_se=r.eqtl_se, eqtl_p=r.eqtl_p))
mk = pd.DataFrame(mk)
mk.to_csv(RES / "marker_rows.tsv", sep="\t", index=False, float_format="%.6g")

both = loc.dropna(subset=["eqtl_p"])
lead_a = loc.loc[loc.aci_p.idxmin()]
lead_n = loc.loc[loc.nai_p.idxmin()]
lead_e = both.loc[both.eqtl_p.idxmin()]
sig = both[(both.aci_p < 1e-8) & (both.eqtl_p < 1e-4)]
summary = dict(
    n_variants=len(loc), n_with_eqtl=len(both),
    aci_lead=dict(rsid=lead_a.rsid, pos=int(lead_a.pos), beta=float(lead_a.aci_beta), p=float(lead_a.aci_p)),
    nai_lead=dict(rsid=lead_n.rsid, pos=int(lead_n.pos), beta=float(lead_n.nai_beta), p=float(lead_n.nai_p)),
    eqtl_lead=dict(rsid=lead_e.rsid, pos=int(lead_e.pos), beta=float(lead_e.eqtl_beta), p=float(lead_e.eqtl_p)),
    n_sig_both=len(sig), n_sig_both_concordant=int((np.sign(sig.aci_beta) == np.sign(sig.eqtl_beta)).sum()),
    r_z=float(np.corrcoef(both.aci_beta / both.aci_se, both.eqtl_beta / both.eqtl_se)[0, 1]),
    # donors in the eQTL dataset: the largest allele number (an) over the rows, halved
    eqtl_n_donors=int(pd.to_numeric(eq["an"], errors="raise").max()) // 2,
)
json.dump(summary, open(RES / "locus_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1, sort_keys=True))
print(mk.to_string())
