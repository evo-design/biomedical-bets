#!/usr/bin/env python3
"""Look up the 1p32 variants and the PTH control variants in every cohort, orient each estimate to the risk allele
(or the PTH-raising allele for controls), and compute the derived tests the page reports.

Inputs: region and target extracts written by fetch_data.sh, and results/pth_at_positions.tsv and
results/biovu_targets.tsv from 01_scan.py. Writes results/lookups.tsv and results/stats.json.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A))
from common import CONTROLS, TARGETS, ivw, p_from_z, se_from_p  # noqa: E402

D = DATA / "parathyroid-1p32"
R = A / "results"
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

PAN = {  # Pan-UKBB phenotype file -> (trait label, binary?)
    "biomarkers-30680-both_sexes-irnt": ("calcium", False),
    "biomarkers-30600-both_sexes-irnt": ("albumin", False),
    "biomarkers-30610-both_sexes-irnt": ("alkaline phosphatase", False),
    "biomarkers-30700-both_sexes-irnt": ("creatinine", False),
    "biomarkers-30720-both_sexes-irnt": ("cystatin C", False),
    "biomarkers-30810-both_sexes-irnt": ("phosphate", False),
    "biomarkers-30890-both_sexes-irnt": ("25-hydroxyvitamin D", False),
    "icd10-E21-both_sexes": ("hyperparathyroidism (ICD-10 E21)", True),
    "phecode-252.1-both_sexes": ("hyperparathyroidism (phecode 252.1)", True),
    "phecode-227.2-both_sexes": ("benign parathyroid neoplasm (phecode 227.2)", True),
    "phecode-585.3-both_sexes": ("chronic kidney disease (phecode 585.3)", True),
    "icd10-N20-both_sexes": ("kidney or ureter stones (ICD-10 N20)", True),
}
FG = {
    "E4_HYPERPARA": "hyperparathyroidism",
    "E4_PARATHYRO": "disorders of the parathyroid gland",
    "CD2_BENIGN_PARATHYROID": "benign parathyroid neoplasm",
    "N14_CHRONKIDNEYDIS": "chronic kidney disease",
    "N14_RENFAIL": "renal failure",
    "N14_DIALYSIS": "dialysis",
}
GC = {  # GWAS Catalog accession -> (cohort, ancestry, trait, binary?)
    "GCST90475693": ("MVP", "EUR", "hyperparathyroidism (phecode 252.1)", True),
    "GCST90476138": ("MVP", "EUR", "renal secondary hyperparathyroidism (phecode 588.2)", True),
    "GCST90475692": ("MVP", "AFR", "hyperparathyroidism (phecode 252.1)", True),
    "GCST90476137": ("MVP", "AFR", "renal secondary hyperparathyroidism (phecode 588.2)", True),
    "GCST90479894": ("MVP", "ALL", "hyperparathyroidism (phecode 252.1)", True),
    "GCST90480386": ("MVP", "ALL", "renal secondary hyperparathyroidism (phecode 588.2)", True),
    "GCST90475176": ("MVP", "EUR", "calcium", False),
    "GCST90475175": ("MVP", "AFR", "calcium", False),
    "GCST90475174": ("MVP", "AMR", "calcium", False),
    "GCST90477331": ("MVP", "AMR", "hyperparathyroidism (phecode 252.1)", True),
    "GCST90475282": ("MVP", "EUR", "eGFR", False),
    "GCST90476724": ("MVP", "AFR", "eGFR", False),
    "GCST90476128": ("MVP", "EUR", "chronic kidney disease stage III (phecode 585.33)", True),
    "GCST90476127": ("MVP", "AFR", "chronic kidney disease stage III (phecode 585.33)", True),
    "GCST90475705": ("MVP", "EUR", "vitamin D deficiency (phecode 261.4)", True),
    "GCST90476145": ("MVP", "EUR", "kidney calculus (phecode 594.1)", True),
    "GCST90242201": ("INTERVAL", "EUR", "PTH (SomaScan)", False),
    "GCST90012717": ("BioVU", "EUR", "phosphate", False),
    "GCST90473188": ("UK Biobank genomes", "EUR", "hyperparathyroidism (ICD-10 E21)", True),
}
BIOVU = {"GCST90012622": "calcium", "GCST90012708": "PTH (clinical intact)", "GCST90012780": "25-hydroxyvitamin D"}


def orient(var, ea, oa, beta, af):
    """Return (beta, af, allele) for the risk allele of var, or None when the file's alleles do not match."""
    t = TARGETS[var]
    risk = t["risk"]
    if risk is None:                      # C1orf185 stop-gain: keep the file's effect allele (the rare allele)
        return beta, af, ea
    other = t["ref"] if risk == t["alt"] else t["alt"]
    pairs = [(risk, other)]
    if {risk, other} not in ({"A", "T"}, {"C", "G"}):   # reverse-strand match only for non-palindromic alleles
        pairs.append((COMP[risk], COMP[other]))
    for r, o in pairs:
        if (ea, oa) == (r, o):
            return beta, af, risk
        if (ea, oa) == (o, r):
            return -beta, 1 - af, risk
    return None


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return float("nan")
    return v


def pan_rows():
    out = []
    for ph, (trait, binary) in PAN.items():
        df = pd.read_csv(D / "panukbb" / f"{ph}.region.tsv", sep="\t", dtype={"chr": str}, na_values=["NA", ""])
        for var, t in TARGETS.items():
            hits = df[(df.chr == t["chr"]) & (df.pos == t["pos37"])]
            for _, h in hits.iterrows():
                for anc in ("EUR", "AFR"):
                    b = num(h.get(f"beta_{anc}"))
                    if math.isnan(b):
                        continue
                    af = num(h.get(f"af_{anc}", h.get(f"af_controls_{anc}")))
                    o = orient(var, h.alt, h.ref, b, af)
                    if o is None:
                        continue
                    out.append(dict(cohort="Pan-UKBB", ancestry=anc, trait=trait, binary=binary, variant=var, allele=o[2],
                                    beta=o[0], se=num(h[f"se_{anc}"]), p=10 ** -num(h[f"neglog10_pval_{anc}"]), af=o[1],
                                    source=ph))
    return out


def fg_rows():
    out = []
    for ep, trait in FG.items():
        df = pd.read_csv(D / "finngen" / f"{ep}.region.tsv", sep="\t", dtype={"#chrom": str})
        for var, t in TARGETS.items():
            if t["chr"] != "1":
                continue
            for _, h in df[df.pos == t["pos38"]].iterrows():
                o = orient(var, h.alt, h.ref, h.beta, h.af_alt)
                if o is None:
                    continue
                out.append(dict(cohort="FinnGen R12", ancestry="FIN", trait=trait, binary=True, variant=var, allele=o[2],
                                beta=o[0], se=h.sebeta, p=h.pval, af=o[1], source=ep))
    return out


def gc_rows():
    out = []
    for acc, (cohort, anc, trait, binary) in GC.items():
        df = pd.read_csv(D / "gwascat" / f"{acc}.targets.tsv", sep="\t", dtype=str)
        pos_col = "base_pair_location" if "base_pair_location" in df else "hm_pos"
        ea_col = "effect_allele" if "effect_allele" in df else "hm_effect_allele"
        oa_col = "other_allele" if "other_allele" in df else "hm_other_allele"
        for var, t in TARGETS.items():
            for _, h in df[(df.chromosome == t["chr"]) & (df[pos_col] == str(t["pos38"]))].iterrows():
                p = num(h["p_value"])
                b = num(h.get("beta"))
                se = num(h.get("standard_error"))
                if math.isnan(b):
                    b = math.log(num(h["odds_ratio"]))
                    se = se_from_p(b, p)
                o = orient(var, h[ea_col], h[oa_col], b, num(h.get("effect_allele_frequency")))
                if o is None:
                    continue
                out.append(dict(cohort=cohort, ancestry=anc, trait=trait, binary=binary, variant=var, allele=o[2], beta=o[0],
                                se=se, p=p, af=o[1], source=acc, n=num(h.get("n"))))
    return out


def loya_rows():
    df = pd.read_csv(R / "pth_at_positions.tsv", sep="\t", dtype={"chromosome": str})
    out = []
    for var, t in TARGETS.items():
        for _, h in df[(df.chromosome == t["chr"]) & (df.base_pair_location == t["pos37"])].iterrows():
            o = orient(var, h.effect_allele, h.other_allele, h.beta, h.effect_allele_frequency)
            if o is None:
                continue
            out.append(dict(cohort="UK Biobank Olink", ancestry="EUR", trait="PTH (Olink)", binary=False, variant=var,
                            allele=o[2], beta=o[0], se=h.standard_error, p=h.p_value, af=o[1], source="GCST90470372",
                            n=h.n))
    return out


def biovu_rows():
    df = pd.read_csv(R / "biovu_targets.tsv", sep="\t", dtype={"chromosome": str})
    out = []
    for var, t in TARGETS.items():
        for _, h in df[(df.chromosome == t["chr"]) & (df.base_pair_location == t["pos37"])].iterrows():
            o = orient(var, h.A1, h.A2, h.BETA, h.AF1)
            if o is None:
                continue
            out.append(dict(cohort="BioVU", ancestry="EUR", trait=BIOVU[h.acc], binary=False, variant=var, allele=o[2],
                            beta=o[0], se=h.SE, p=h.p_value, af=o[1], source=h.acc, n=h.N))
    return out


def get(L, cohort, anc, trait, var):
    m = L[(L.cohort == cohort) & (L.ancestry == anc) & (L.trait == trait) & (L.variant == var)]
    if len(m) != 1:
        raise RuntimeError(f"expected one row for {cohort}/{anc}/{trait}/{var}, found {len(m)}")
    return m.iloc[0]


def diff_test(L, anc, var, trait_a, trait_b):
    a, b = get(L, "MVP", anc, trait_a, var), get(L, "MVP", anc, trait_b, var)
    z = (a.beta - b.beta) / math.hypot(a.se, b.se)
    return {"logor_252_1": a.beta, "se_252_1": a.se, "logor_588_2": b.beta, "se_588_2": b.se, "or_588_2": math.exp(b.beta),
            "p_588_2": b.p, "or_252_1": math.exp(a.beta), "z": z, "p_one_sided": p_from_z(z) / 2}


def main():
    L = pd.DataFrame(pan_rows() + fg_rows() + gc_rows() + loya_rows() + biovu_rows())
    L = L.sort_values(["cohort", "ancestry", "trait", "variant", "source"]).reset_index(drop=True)
    L.to_csv(R / "lookups.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"lookups: {len(L)} rows", flush=True)

    S = {}
    # Non-renal against renal secondary hyperparathyroidism in MVP (independent-samples z; the two analyses share
    # controls, so this is conservative).
    S["mvp_eur_252_vs_588"] = diff_test(L, "EUR", "rs112174050", "hyperparathyroidism (phecode 252.1)",
                                        "renal secondary hyperparathyroidism (phecode 588.2)")
    S["mvp_afr_252_vs_588"] = diff_test(L, "AFR", "rs78132596", "hyperparathyroidism (phecode 252.1)",
                                        "renal secondary hyperparathyroidism (phecode 588.2)")
    S["mvp_afr_tag2_252_vs_588"] = diff_test(L, "AFR", "rs80219979", "hyperparathyroidism (phecode 252.1)",
                                             "renal secondary hyperparathyroidism (phecode 588.2)")
    S["mvp_all_252_vs_588"] = diff_test(L, "ALL", "rs112174050", "hyperparathyroidism (phecode 252.1)",
                                        "renal secondary hyperparathyroidism (phecode 588.2)")
    # Plasma or serum PTH: inverse-variance meta-analysis of the three cohorts, with and without UK Biobank.
    pth = [get(L, "UK Biobank Olink", "EUR", "PTH (Olink)", "rs112174050"),
           get(L, "INTERVAL", "EUR", "PTH (SomaScan)", "rs112174050"),
           get(L, "BioVU", "EUR", "PTH (clinical intact)", "rs112174050")]
    b, s, p, q = ivw([x.beta for x in pth], [x.se for x in pth])
    b2, s2, p2, _ = ivw([x.beta for x in pth[1:]], [x.se for x in pth[1:]])
    S["pth_meta"] = {"beta": b, "se": s, "p": p, "cochran_q": q, "beta_without_ukb": b2, "se_without_ukb": s2,
                     "p_without_ukb": p2}
    # PTH-assay positive controls in the UK Biobank Olink file.
    S["pth_controls"] = {CONTROLS[v]: {k: float(get(L, "UK Biobank Olink", "EUR", "PTH (Olink)", v)[k])
                                       for k in ("beta", "se", "p")} for v in CONTROLS}

    # Study sizes (GWAS Catalog metadata).
    sizes = {}
    for acc in list(GC) + ["GCST90470372", "GCST90012622", "GCST90012708", "GCST90012780"]:
        j = json.load(open(D / "gwascat" / f"{acc}.study.json"))
        sizes[acc] = j["initial_sample_size"]
    S["study_sizes"] = sizes

    # Parathyroid expression of the candidate genes (Human Protein Atlas consensus nTPM).
    h = pd.read_csv(D / "hpa" / "rna_tissue_consensus.tsv", sep="\t")
    genes = ["C1orf185", "CDKN2C", "RNF11", "TTC39A", "FAF1"]
    hp = h[(h["Gene name"].isin(genes)) & (h.Tissue == "parathyroid gland")]
    S["hpa_parathyroid_ntpm"] = {g: float(hp[hp["Gene name"] == g].nTPM.iloc[0]) for g in genes}
    c1 = h[h["Gene name"] == "C1orf185"].sort_values("nTPM", ascending=False)
    S["hpa_c1orf185_top_tissue"] = {"tissue": c1.Tissue.iloc[0], "ntpm": float(c1.nTPM.iloc[0])}

    # GTEx v8: significant single-tissue eQTL/sQTL rows for the lead and its two proxies (r2 = 1 in 1000 Genomes EUR); SORT1 variant as control.
    gt = {}
    for f in sorted((D / "gtex").glob("*.json")):
        gt[f.stem] = len(json.load(open(f))["data"])
    S["gtex_rows"] = gt
    json.dump(S, open(R / "stats.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(S, indent=1, sort_keys=True)[:3000])


if __name__ == "__main__":
    main()
