#!/usr/bin/env python3
"""The common-variant platelet signal at ATP13A1: linkage ceiling, the two known common alleles, their haplotype
relation, their effect on ATP13A1 expression, and the heterozygous knockout mouse.

Inputs (DL/, from fetch_data.sh): Pan-UKB European (EUR) summary statistics for platelet count and plateletcrit
within 1 Mb of ATP13A1 (GRCh37); Ensembl REST LD and allele frequencies (1000 Genomes phase 3); GTEx v8 eQTLs of
rs3841260; IMPC Atp13a1 platelet-count result. Uses results/numbers_burden.json for the per-allele pLoF effect.

Linkage ceiling. A common variant could produce a rare-variant burden signal only through linkage with the carriers'
haplotypes, and the bias it could induce is at most its own per-allele effect. The naive ceiling is the largest
absolute EUR beta among common (allele frequency 1-99%) genome-wide significant (P < 5e-8) variants in the window,
divided by the per-allele pLoF effect (25 x burden beta). The direction-aware ceiling counts only the allele that
moves the trait in the direction of the pLoF effect: if every pLoF allele sat on haplotypes carrying that allele
(frequency f), the bias would be |beta| x (1 - f). Ratios below 0.5 mean linkage cannot produce most of the effect.

Outputs (results/): common_variants_<field>.tsv (genome-wide significant common EUR variants in the window),
known_alleles.tsv (rs45522544 and rs3841260 rows), gtex_rs3841260.tsv, numbers_locus.json.
"""
import numpy as np
import pandas as pd

from common import (DL, RES, CHR37, START37, END37, WINDOW, LEAD_SNV, DEL, BURDEN_WEIGHT, load_json, write_json)

AF_LO, AF_HI, GWS = 0.01, 0.99, 5e-8
POS37 = {LEAD_SNV: (19765499, "C", "T"), DEL: (19756073, "AGCC", "A")}
nb = load_json(RES / "numbers_burden.json")

out = {"window_bp": WINDOW, "af_lo": AF_LO, "af_hi": AF_HI, "gws": GWS, "ceiling": {}, "alleles": {}}
known = []
for code in ["30080", "30090"]:
    d = pd.read_csv(DL / "panukb" / f"continuous-{code}-both_sexes-irnt_atp13a1_1Mb.tsv", sep="\t",
                    dtype={"chr": str}, na_values=["NA"], keep_default_na=False)
    d = d[(d.chr == CHR37) & (d.pos >= START37 - WINDOW) & (d.pos <= END37 + WINDOW)]
    if len(d) < 1000:
        raise RuntimeError(f"only {len(d)} Pan-UKB rows in the window for {code}")
    # low_confidence_EUR is read as True/False (pandas booleans), so compare case-insensitively
    e = d[~d.low_confidence_EUR.astype(str).str.lower().eq("true") & d.beta_EUR.notna() & d.af_EUR.notna()].copy()
    e["p_EUR"] = 10 ** (-e.neglog10_pval_EUR)
    com = e[(e.af_EUR >= AF_LO) & (e.af_EUR <= AF_HI) & (e.p_EUR < GWS)].copy()
    if com.empty:
        raise RuntimeError(f"no common genome-wide significant variants for {code}")
    plof = BURDEN_WEIGHT * nb["burden"]["pLoF"][code]["beta"]          # per-allele pLoF effect (negative)
    sgn = np.sign(plof)
    com["f_dir"] = np.where(np.sign(com.beta_EUR) == sgn, com.af_EUR, 1 - com.af_EUR)
    com["max_bias"] = com.beta_EUR.abs() * (1 - com.f_dir)
    com = com.sort_values("pos")
    com[["chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "neglog10_pval_EUR", "f_dir", "max_bias"]].to_csv(
        RES / f"common_variants_{code}.tsv", sep="\t", index=False, float_format="%.6g")
    top_n = com.loc[com.beta_EUR.abs().idxmax()]
    top_d = com.loc[com.max_bias.idxmax()]
    out["ceiling"][code] = dict(
        n_rows=int(len(d)), n_common_gws=int(len(com)), plof_per_allele=float(plof),
        naive_max_abs_beta=float(abs(top_n.beta_EUR)), naive_ratio=float(abs(top_n.beta_EUR) / abs(plof)),
        naive_top_pos=int(top_n.pos), naive_top_af=float(top_n.af_EUR),
        dir_max_bias=float(top_d.max_bias), dir_ratio=float(top_d.max_bias / abs(plof)), dir_top_pos=int(top_d.pos),
        dir_top_af=float(top_d.af_EUR), dir_top_beta=float(top_d.beta_EUR))
    for rs, (pos, ref, alt) in POS37.items():
        r = e[(e.pos == pos) & (e.ref == ref) & (e.alt == alt)]
        if len(r) != 1:
            raise RuntimeError(f"{rs}: expected one Pan-UKB EUR row at {pos} {ref}>{alt}, found {len(r)}")
        r = r.iloc[0]
        rec = dict(rs=rs, field=code, pos37=pos, ref=ref, alt=alt, af_EUR=float(r.af_EUR), beta_EUR=float(r.beta_EUR),
                   se_EUR=float(r.se_EUR), neglog10_p=float(r.neglog10_pval_EUR))
        known.append(rec)
        out["alleles"][f"{rs}_{code}"] = {k: v for k, v in rec.items() if k not in ("rs", "field", "ref", "alt")}
pd.DataFrame(known).to_csv(RES / "known_alleles.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ haplotype relation (1000 Genomes phase 3)
def freq(rs, allele, pop="1000GENOMES:phase_3:EUR"):
    v = load_json(DL / "ensembl" / f"variation_{rs}.json")
    f = [p["frequency"] for p in v["populations"] if p["population"] == pop and p["allele"] == allele]
    if len(f) != 1:
        raise RuntimeError(f"{rs} {allele} {pop}: {f}")
    return float(f[0])


ld = {}
for pop in ["EUR", "GBR"]:
    j = load_json(DL / "ensembl" / f"ld_{LEAD_SNV}_{DEL}_{pop}.json")
    if len(j) != 1:
        raise RuntimeError(f"LD {pop}: {j}")
    pa, pb = freq(LEAD_SNV, "T", f"1000GENOMES:phase_3:{pop}"), freq(DEL, "-", f"1000GENOMES:phase_3:{pop}")
    # r2 expected if every E556K-T allele sits on a deletion haplotype (complete nesting, D = pa(1 - pb)) and if
    # every one sits on a non-deletion haplotype (D = -pa pb)
    nested = pa * (1 - pb) / ((1 - pa) * pb)
    opposite = pa * pb / ((1 - pa) * (1 - pb))
    ld[pop] = dict(r2=float(j[0]["r2"]), d_prime=float(j[0]["d_prime"]), af_e556k=pa, af_del=pb,
                   r2_if_nested=nested, r2_if_opposite=opposite)
out["ld"] = ld

# ------------------------------------------------------------------ GTEx v8: rs3841260 (deletion = alt allele)
st = pd.DataFrame(load_json(DL / "gtex" / f"steqtl_{DEL}.json")["data"])
st = st[["geneSymbol", "gencodeId", "tissueSiteDetailId", "nes", "pValue"]].sort_values(["geneSymbol", "tissueSiteDetailId"])
st.to_csv(RES / "gtex_rs3841260.tsv", sep="\t", index=False, float_format="%.6g")
a = st[st.geneSymbol == "ATP13A1"]
wb = load_json(DL / "gtex" / f"dyneqtl_{DEL}_ATP13A1_Whole_Blood.json")
mau2 = st[(st.geneSymbol == "MAU2") & (st.tissueSiteDetailId == "Whole_Blood")]
out["gtex"] = dict(n_tissues_atp13a1=int(len(a)), n_positive_atp13a1=int((a.nes > 0).sum()),
                   nes_min=float(a.nes.min()), nes_max=float(a.nes.max()),
                   other_genes=sorted(set(st.geneSymbol) - {"ATP13A1"}),
                   whole_blood_atp13a1_nes=float(wb["nes"]), whole_blood_atp13a1_p=float(wb["pValue"]),
                   whole_blood_atp13a1_threshold=float(wb["pValueThreshold"]),
                   mau2_whole_blood_nes=float(mau2.nes.iloc[0]), mau2_whole_blood_p=float(mau2.pValue.iloc[0]))
print(a.to_string())

# ------------------------------------------------------------------ IMPC heterozygous knockout mice
docs = load_json(DL / "impc" / "atp13a1_platelet_count.json")["response"]["docs"]
het = [x for x in docs if x.get("zygosity") == "heterozygote"]
if len(het) != 1:
    raise RuntimeError(f"expected one heterozygous IMPC platelet-count result, found {len(het)}")
h = het[0]
out["impc"] = dict(estimate=float(h["genotype_effect_parameter_estimate"]), se=float(h["genotype_effect_stderr_estimate"]),
                   p=float(h["p_value"]), n_mut=int(h["male_mutant_count"]) + int(h["female_mutant_count"]),
                   n_ctrl=int(h["male_control_count"]) + int(h["female_control_count"]),
                   allele=h["allele_symbol"], centre=h["phenotyping_center"], method=h["statistical_method"],
                   interaction_significant=bool(h["interaction_significant"]),
                   interaction_p=float(h["interaction_effect_p_value"]),
                   n_mut_female=int(h["female_mutant_count"]), n_mut_male=int(h["male_mutant_count"]),
                   female_estimate=float(h["female_ko_parameter_estimate"]), female_p=float(h["female_ko_effect_p_value"]),
                   male_estimate=float(h["male_ko_parameter_estimate"]), male_p=float(h["male_ko_effect_p_value"]))
write_json(out, RES / "numbers_locus.json")
import json
print(json.dumps({k: out[k] for k in ["ceiling", "alleles", "ld", "gtex", "impc"]}, indent=1))
print("02_locus.py: done")
