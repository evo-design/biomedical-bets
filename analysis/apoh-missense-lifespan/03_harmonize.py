"""Step 3: align outcome GWAS to the alternative allele of each APOH pQTL credible-set member and compute Wald ratios.

For each Olink APOH credible set (signal, ranked by log Bayes factor) and each outcome, the instrument is the member
with the highest posterior inclusion probability that is present in the outcome file with matching alleles (the lead
itself when present). Wald ratio = outcome beta / pQTL beta (per SD of Olink APOH), SE = outcome SE / |pQTL beta|.
GRCh38 positions are placed on GRCh37 with the UCSC chain for the GRCh37 outcome files.
Outputs: results/members_lifted.tsv, results/outcome_matches.tsv, results/wald.tsv, and
results/locus_annotation.json (FinnGen case and control counts and Ensembl gene coordinates, read by steps 5 and 6).
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import DL, OLINK, RES, lift, load_chain, norm_p, read_region, write_tsv  # noqa: E402

OUTCOMES = {  # key: (label, build)
    "timmers": ("Parental lifespan (Timmers 2019)", 37),
    "deelen90": ("Survival to the 90th percentile age (Deelen 2019)", 37),
    "FG_RX_STATIN": ("Statin purchase (FinnGen R12)", 38),
    "FG_I9_AF": ("Atrial fibrillation (FinnGen R12)", 38),
    "PU_30780": ("LDL cholesterol (Pan-UKBB)", 37),
    "PU_30640": ("Apolipoprotein B (Pan-UKBB)", 37),
    "PU_30870": ("Triglycerides (Pan-UKBB)", 37),
    "PU_30790": ("Lipoprotein(a) (Pan-UKBB)", 37),
}

# ------------------------------------------------------------------ pQTL members, lifted to GRCh37
sets = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
var = pd.read_csv(RES / "ot_set_variants.tsv.gz", sep="\t")
ol = sets[sets["studyId"] == OLINK][["id", "rank", "leadVariantId", "logBayesFactor"]]
mem = var.merge(ol, left_on="credibleSetId", right_on="id")
mem[["chr", "pos38", "ref", "alt"]] = mem["variantId"].str.split("_", expand=True)
mem["pos38"] = mem["pos38"].astype(int)
blocks = load_chain(DL / "ucsc" / "hg38ToHg19.over.chain.gz", "chr17")
lifted = [lift(blocks, p) for p in mem["pos38"]]
mem["chr37"] = [x[0] for x in lifted]
mem["pos37"] = [x[1] for x in lifted]
mem["strand37"] = [x[2] for x in lifted]
if mem["pos37"].isna().any() or (mem["strand37"] != "+").any() or (mem["chr37"] != "17").any():
    raise SystemExit("a member variant did not lift cleanly to GRCh37 chr17 (+ strand)")
mem["pos37"] = mem["pos37"].astype(int)
mem["is_lead"] = mem["variantId"] == mem["leadVariantId"]
mem = mem.sort_values(["rank", "posteriorProbability", "variantId"], ascending=[True, False, True])
write_tsv(mem[["rank", "leadVariantId", "variantId", "is_lead", "posteriorProbability", "reportedBeta",
               "reportedStandardError", "conditionalBeta", "effectAlleleFrequency", "pos37"]], RES / "members_lifted.tsv")

# ------------------------------------------------------------------ outcome rows (effect allele, other allele, beta, se, p)
out = []
t = pd.read_csv(RES / "timmers_apoh_window.tsv", sep="\t", dtype=str)
out.append(pd.DataFrame({"outcome": "timmers", "pos": t["pos"].astype(int), "ea": t["a1"].str.upper(),
                         "oa": t["a0"].str.upper(), "beta": t["beta1"].astype(float), "se": t["se"].astype(float),
                         "p": t["p"].astype(float), "eaf": t["freq1"].astype(float), "rsid": t["rsid"]}))
d = pd.read_csv(RES / "deelen_apoh_window.tsv", sep="\t", dtype=str)
out.append(pd.DataFrame({"outcome": "deelen90", "pos": d["Position"].astype(int), "ea": d["EA"].str.upper(),
                         "oa": d["NEA"].str.upper(), "beta": d["Beta"].astype(float), "se": d["SE"].astype(float),
                         "p": d["P-value"].astype(float), "eaf": d["EAF"].astype(float), "rsid": d["SNP"]}))
for ep in ("RX_STATIN", "I9_AF"):
    f = read_region(DL / "finngen" / f"{ep}_apoh.tsv.gz")
    out.append(pd.DataFrame({"outcome": f"FG_{ep}", "pos": f["pos"].astype(int), "ea": f["alt"], "oa": f["ref"],
                             "beta": f["beta"].astype(float), "se": f["sebeta"].astype(float),
                             "p": f["pval"].astype(float), "eaf": f["af_alt"].astype(float), "rsid": f["rsids"]}))
for code in ("30780", "30640", "30870", "30790"):
    f = read_region(DL / "panukb" / f"biomarkers-{code}-both_sexes-irnt_apoh.tsv.gz")
    f = f[f["beta_EUR"].notna() & (f["beta_EUR"] != "NA")]
    out.append(pd.DataFrame({"outcome": f"PU_{code}", "pos": f["pos"].astype(int), "ea": f["alt"], "oa": f["ref"],
                             "beta": f["beta_EUR"].astype(float), "se": f["se_EUR"].astype(float),
                             "p": 10 ** (-f["neglog10_pval_EUR"].astype(float)), "eaf": f["af_EUR"].astype(float),
                             "rsid": ""}))
out = pd.concat(out, ignore_index=True)

# ------------------------------------------------------------------ match on position and alleles
rows = []
for key, (label, build) in OUTCOMES.items():
    o = out[out["outcome"] == key]
    posk = "pos37" if build == 37 else "pos38"
    m = mem.merge(o, left_on=posk, right_on="pos", how="inner")
    same = (m["ea"] == m["alt"]) & (m["oa"] == m["ref"])
    flip = (m["ea"] == m["ref"]) & (m["oa"] == m["alt"])
    m = m[same | flip].copy()
    s = np.where(same[same | flip], 1.0, -1.0)
    m["b_out"] = s * m["beta"]
    m["eaf_out_alt"] = np.where(s > 0, m["eaf"], 1 - m["eaf"])
    m["label"] = label
    rows.append(m)
mt = pd.concat(rows, ignore_index=True)
mt = mt.rename(columns={"reportedBeta": "b_exp", "reportedStandardError": "se_exp", "se": "se_out", "p": "p_out",
                        "posteriorProbability": "pip", "effectAlleleFrequency": "eaf_exp"})
mt["wald"] = mt["b_out"] / mt["b_exp"]
mt["wald_se"] = mt["se_out"] / mt["b_exp"].abs()
mt["wald_p"] = [norm_p(z) for z in mt["wald"] / mt["wald_se"]]
keep = ["outcome", "label", "rank", "leadVariantId", "variantId", "is_lead", "pip", "b_exp", "se_exp", "eaf_exp",
        "b_out", "se_out", "p_out", "eaf_out_alt", "wald", "wald_se", "wald_p", "rsid"]
mt = mt.sort_values(["outcome", "rank", "pip", "variantId"], ascending=[True, True, False, True])[keep]
write_tsv(mt, RES / "outcome_matches.tsv")
best = mt.groupby(["outcome", "rank"], sort=True).head(1).reset_index(drop=True)
best["proxy"] = ~best["is_lead"]
write_tsv(best, RES / "wald.tsv")
print(best[["outcome", "rank", "variantId", "pip", "b_exp", "wald", "wald_se", "wald_p"]].to_string(), flush=True)

# ------------------------------------------------------------------ small extract read by 05_numbers.py and 06_fig1.py
# (so that `run_all.sh figures` reads committed files only)
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
annot = {"finngen_counts": {ep: {"num_cases": int(man.loc[ep, "num_cases"]), "num_controls": int(man.loc[ep, "num_controls"])}
                            for ep in ("RX_STATIN", "I9_AF")},
         "genes_grch38": {}}
for g in ("APOH", "PRKCA"):
    d = json.loads((DL / "ensembl" / f"gene_{g}.json").read_text())
    annot["genes_grch38"][g] = {"id": f"{d['id']}.{d['version']}", "start": int(d["start"]), "end": int(d["end"])}
with open(RES / "locus_annotation.json", "w") as f:
    json.dump(annot, f, indent=1, sort_keys=True)
    f.write("\n")
print("wrote results/locus_annotation.json", flush=True)
