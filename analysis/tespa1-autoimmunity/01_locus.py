#!/usr/bin/env python3
"""Step 1: R282C and R19H across FinnGen release 12 endpoints, the non-Finnish per-study estimates, and the variant
annotation.

Reads data/tespa1-autoimmunity/dl/ (fetch_data.sh). Writes
  results/endpoints.tsv      R282C (and R19H) log-odds per allele for the 15 endpoints, with case and control counts
  results/replication.tsv    MVP Europeans and UK Biobank estimates from the FinnGen meta-analysis files, combined
  results/numbers_locus.json values used on the page
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "tespa1-autoimmunity" / "dl"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

R282C = "12:54963054:G:A"   # rs183884396
R19H = "12:54974507:C:T"    # rs62623446
# Endpoint, short label, group. Groups: atopic (published arm), autoimmune (new arm), composite (contains thyroid
# disease), thyroid (follows a linked variant), lymphoma (new arm).
ENDPOINTS = [
    ("L12_ATOPIC", "Atopic dermatitis", "atopic"),
    ("ASTHMA_CHILD_EXMORE", "Childhood asthma", "atopic"),
    ("ALLERG_RHINITIS", "Allergic rhinitis", "atopic"),
    ("J10_ASTHMA_EXMORE", "Asthma", "atopic"),
    ("AUTOIMMUNE", "Autoimmune disease, all", "composite"),
    ("AUTOIMMUNE_NONTHYROID", "Autoimmune disease, non-thyroid", "autoimmune"),
    ("D3_SARCOIDOSIS", "Sarcoidosis", "autoimmune"),
    ("T1D", "Type 1 diabetes", "autoimmune"),
    ("K11_COELIAC", "Coeliac disease", "autoimmune"),
    ("L12_PSORIASIS", "Psoriasis", "autoimmune"),
    ("M13_RHEUMA", "Rheumatoid arthritis", "autoimmune"),
    ("K11_IBD_STRICT", "Inflammatory bowel disease", "autoimmune"),
    ("E4_HYTHY_AI_STRICT", "Autoimmune hypothyroidism", "thyroid"),
    ("C3_NONHODGKIN_EXALLC", "Non-Hodgkin lymphoma", "lymphoma"),
    ("CD2_NONFOLLICULAR_LYMPHOMA_EXALLC", "Non-follicular lymphoma", "lymphoma"),
]


def load_ss(ep):
    df = pd.read_csv(DL / "finngen" / f"ss_{ep}.tsv", sep="\t", dtype={"#chrom": str})
    df["v"] = df["#chrom"] + ":" + df["pos"].astype(str) + ":" + df["ref"] + ":" + df["alt"]
    if df["v"].duplicated().any():
        raise RuntimeError(f"{ep}: duplicated variant ids")
    return df.set_index("v")


man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
rows = []
for ep, label, group in ENDPOINTS:
    ss = load_ss(ep)
    for name, v in (("R282C", R282C), ("R19H", R19H)):
        if v not in ss.index:
            raise RuntimeError(f"{ep}: {v} missing")
        r = ss.loc[v]
        rows.append({"endpoint": ep, "label": label, "group": group, "variant": name, "id": v,
                     "beta": float(r.beta), "se": float(r.sebeta), "p": float(r.pval), "af": float(r.af_alt),
                     "z": float(r.beta / r.sebeta), "n_cases": int(man.loc[ep, "num_cases"]),
                     "n_controls": int(man.loc[ep, "num_controls"])})
end = pd.DataFrame(rows)
end.to_csv(OUT / "endpoints.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- non-Finnish estimates (meta-analysis files)
def meta_row(fn):
    m = pd.read_csv(DL / "meta" / fn, sep="\t", dtype={"#CHR": str})
    r = m[(m.POS == 54963054) & (m.REF == "G") & (m.ALT == "A")]
    if len(r) != 1:
        raise RuntimeError(f"{fn}: {len(r)} rows for R282C")
    return r.iloc[0]


META = [  # file, FinnGen endpoint, per-study column prefixes
    ("ukbb_AUTOIMMUNE.tsv", "AUTOIMMUNE", ["UKBB"]),
    ("ukbb_AUTOIMMUNE_NONTHYROID.tsv", "AUTOIMMUNE_NONTHYROID", ["UKBB"]),
    ("mvpukbb_E4_HYTHY_AI_STRICT.tsv", "E4_HYTHY_AI_STRICT", ["MVP_EUR", "ukbb"]),
    ("mvpukbb_L12_PSORIASIS.tsv", "L12_PSORIASIS", ["MVP_EUR", "ukbb"]),
    ("mvpukbb_M13_RHEUMA.tsv", "M13_RHEUMA", ["MVP_EUR", "ukbb"]),
    ("ukbb_L12_ATOPIC.tsv", "L12_ATOPIC", ["UKBB"]),
    ("ukbb_ALLERG_RHINITIS.tsv", "ALLERG_RHINITIS", ["UKBB"]),
    ("mvpukbb_J10_ASTHMA_EXMORE.tsv", "J10_ASTHMA_EXMORE", ["MVP_EUR", "ukbb"]),
    ("mvpukbb_C3_NONHODGKIN_EXALLC.tsv", "C3_NONHODGKIN_EXALLC", ["MVP_EUR", "ukbb"]),
    ("ukbb_C3_NONHODGKIN_EXALLC.tsv", "C3_NONHODGKIN_EXALLC (UKBB file)", ["UKBB"]),
]
fg = end[end.variant == "R282C"].set_index("endpoint")
rep = []
for fn, ep, cohorts in META:
    r = meta_row(fn)
    fg_ep = ep.split(" ")[0]
    bfg = float(fg.loc[fg_ep, "beta"])
    # The file's own FinnGen column must equal the release summary statistics (same release, same variant).
    fgcol = "FINNGEN_beta" if "FINNGEN_beta" in r.index else "fg_beta"
    if abs(float(r[fgcol]) - bfg) > 5e-3:
        raise RuntimeError(f"{fn}: FinnGen beta {r[fgcol]} differs from release value {bfg}")
    bs, ses = [], []
    for c in cohorts:
        b, s = r.get(f"{c}_beta"), r.get(f"{c}_sebeta")
        if pd.isna(b) or pd.isna(s):
            print(f"WARNING: {fn}: no {c} estimate for R282C")
            continue
        b, s = float(b), float(s)
        bs.append(b)
        ses.append(s)
        rep.append({"file": fn, "endpoint": ep, "cohort": c.upper().replace("UKBB", "UKBB"), "beta": b, "se": s,
                    "p": float(r[f"{c}_pval"]), "af": float(r[f"{c}_af_alt"]), "fg_beta": bfg})
    if not bs:
        continue
    w = [1 / s ** 2 for s in ses]
    b = sum(wi * bi for wi, bi in zip(w, bs)) / sum(w)
    se = math.sqrt(1 / sum(w))
    z = b / se
    one_sided = norm.cdf(z) if bfg < 0 else norm.sf(z)
    power = norm.sf(norm.isf(0.05) - abs(bfg) / se)   # one-sided alpha 0.05 at the FinnGen effect size
    rep.append({"file": fn, "endpoint": ep, "cohort": "combined", "beta": b, "se": se,
                "p": 2 * norm.sf(abs(z)), "af": float("nan"), "fg_beta": bfg,
                "one_sided_p": one_sided, "power": power})
rep = pd.DataFrame(rep)
rep.to_csv(OUT / "replication.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- variant annotation
vep = json.load(open(DL / "ensembl" / "vep_12_54963054.json"))[0]
canon = [t for t in vep["transcript_consequences"] if t.get("gene_symbol") == "TESPA1" and t.get("canonical") == 1]
if len(canon) != 1:
    raise RuntimeError("expected one canonical TESPA1 transcript")
c = canon[0]
short = sorted({t["protein_start"] for t in vep["transcript_consequences"]
                if t.get("gene_symbol") == "TESPA1" and "missense_variant" in t.get("consequence_terms", [])})
vep19 = json.load(open(DL / "ensembl" / "vep_12_54974507.json"))[0]
c19 = [t for t in vep19["transcript_consequences"] if t.get("gene_symbol") == "TESPA1" and t.get("canonical") == 1][0]
ld19 = json.load(open(DL / "ld" / "ld_R19H_sisu42_w100k.json"))["ld"]
r2_19 = [x["r2"] for x in ld19 if R282C in (x["variation1"], x["variation2"])]
if len(r2_19) != 1:
    raise RuntimeError("R19H-R282C LD pair not found")
phe = json.load(open(DL / "phewas" / "finngen_r12_12-54963054-G-A.json"))
gn = phe["variant"]["annotation"]["gnomad"]

ukbb_af = rep[(rep.cohort == "UKBB") & (rep.endpoint == "AUTOIMMUNE")]["af"].iloc[0]
fg_af = float(fg.loc["AUTOIMMUNE", "af"])
num = {
    "r282c": {e: {k: fg.loc[e, k] for k in ("beta", "se", "p", "z", "af", "n_cases", "n_controls")} for e in fg.index},
    "r19h": {e: {k: float(end[(end.variant == "R19H") & (end.endpoint == e)][k].iloc[0]) for k in ("beta", "se", "p", "af")}
             for e in fg.index},
    "vep": {"transcript": c["transcript_id"], "aa": c["amino_acids"], "pos": int(c["protein_start"]),
            "short_isoform_pos": int(min(short)), "alphamissense": float(c["alphamissense"]["am_pathogenicity"]),
            "alphamissense_class": c["alphamissense"]["am_class"], "cadd_phred": float(c["cadd_phred"]),
            "r19h_aa": c19["amino_acids"], "r19h_pos": int(c19["protein_start"])},
    "r19h_r282c_r2": float(r2_19[0]),
    "af_finngen": fg_af, "af_ukbb": float(ukbb_af), "af_fold_finngen_over_ukbb": fg_af / float(ukbb_af),
    "gnomad_af_fin": float(gn["AF_fin"]), "gnomad_af_nfe": float(gn["AF_nfe"]),
    "replication": {f"{r.endpoint}|{r.cohort}": {k: (None if pd.isna(getattr(r, k, float('nan'))) else float(getattr(r, k)))
                                                 for k in ("beta", "se", "p", "one_sided_p", "power")}
                    for r in rep.itertuples()},
}
num["r282c"] = {e: {k: (int(v) if k.startswith("n_") else float(v)) for k, v in d.items()} for e, d in num["r282c"].items()}
json.dump(num, open(OUT / "numbers_locus.json", "w"), indent=1, sort_keys=True)

pd.set_option("display.width", 200)
print(end[end.variant == "R282C"][["endpoint", "beta", "se", "p", "af", "n_cases", "n_controls"]].to_string(index=False))
print(end[end.variant == "R19H"][["endpoint", "beta", "se", "p", "af"]].to_string(index=False))
print(rep.to_string(index=False))
print(json.dumps({k: num[k] for k in ("vep", "r19h_r282c_r2", "af_finngen", "af_ukbb", "af_fold_finngen_over_ukbb")}, indent=1))
