#!/usr/bin/env python3
"""Step 2: classify age-changing plasma proteins with a disease colocalization as aligned or opposed.

For each protein that changes with age in Lehallier et al. 2019 (q.Age < 0.05) and whose cis pQTL credible set
colocalizes with an age-related disease (h4 >= 0.8 and a consistent beta-ratio sign), the class is
  aligned   the age change runs in the direction that genetics marks as harmful
            (sign of the age coefficient x sign of the beta ratio > 0: the protein rises with age and alleles that
            raise it raise disease risk, or it falls with age and alleles that lower it raise risk)
  opposed   the age change runs in the genetically protective direction
  mixed     colocalizations of one protein give both classes.

Primary analysis (discovery): UK Biobank Pharma Proteomics Project Olink cis credible sets x FinnGen R12 age-related
endpoints. Second platform: INTERVAL SomaScan credible sets of the same aptamer x FinnGen R12. Second outcome source:
UKB-PPP x GWAS Catalog studies of age-related diseases (some are meta-analyses that include FinnGen). Then exploratory subsets, the agreement between
outcome sources, the base rate of disease colocalization among age and non-age proteins, and positive controls.

Reads DL/lehallier2019 and DATA/age-protein-directions/work (step 1). Writes results/*.tsv and results/tally.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "age-protein-directions"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"

# FinnGen R12 endpoint codes treated as age-related diseases (cardiovascular, cancer, dementia, Parkinson disease,
# type 2 diabetes, kidney disease, COPD, osteoporosis, osteoarthritis, eye diseases of aging, cirrhosis, ALS).
RX = re.compile(r"^(I9_|C3_|G6_AD|G6_DEMENTIA|F5_DEMENTIA|G6_PARKINSON|T2D|E4_DM2|N14_CHRONKIDNEYDIS|N14_RENFAIL|J10_COPD|"
                r"M13_OSTEOPOROSIS|M13_ARTHROSIS|H7_AMD|H7_CATARACT|H7_GLAUCOMA|K11_CIRRHOSIS|CIRRHOSIS|C_STROKE|"
                r"G6_ALS|COPD)")
# GWAS Catalog trait keywords for the same diseases, and words that mark a quantitative trait instead of a disease.
KW = ["coronary", "myocardial infarction", "ischemic heart", "ischaemic heart", "stroke", "atrial fibrillation", "heart failure",
      "hypertension", "type 2 diabetes", "alzheimer", "dementia", "parkinson", "osteoarthritis", "osteoporosis", "chronic kidney",
      "macular degeneration", "glaucoma", "cataract", "venous thromboembolism", "deep vein thrombosis", "pulmonary embolism",
      "peripheral artery", "aortic", "cancer", "carcinoma", "copd", "chronic obstructive"]
# EX also marks outcomes measured within patients (score, scale, mortality, progression), quantitative cardiac or
# vascular measures named after a disease word (stroke volume, aortic diameter, coronary calcification or plaque),
# conditions that are not diseases of aging (congenital bicuspid valve, pregnancy hypertension), interaction effects,
# composite traits with COVID-19, and factor-analysis scores.
# "non-cancer" (the UK Biobank self-reported illness field) is removed before matching so that it does not match "cancer".
EX = ["protein", "level", "measurement", "biomarker", "metabolite", "medication", "treatment", "use of",
      "volume", "diameter", "calcification", "plaque", "score", "scale", "cognition", "glomerular", "dose", "mortality",
      "progression", "aggressiveness", "in mild cognitive impairment", "bicuspid", "gestational", "preeclampsia",
      "maternal hypertension", "interaction", "covid", "factor analysis"]
UNIPROT = r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"
OUT = {}


def binom(a, o):
    bt = stats.binomtest(a, a + o, 0.5)
    ci = bt.proportion_ci(method="exact")
    return {"aligned": int(a), "opposed": int(o), "fraction_aligned": a / (a + o), "ci_low": ci.low, "ci_high": ci.high,
            "p": bt.pvalue}


def classify(pairs, label):
    """pairs: rows of one colocalization each, with unit, q.Age, Coefficient.Age, h4, betaRatioSignAverage."""
    h = pairs[(pairs.h4 >= 0.8) & (pairs.betaRatioSignAverage.abs() == 1) & (pairs["q.Age"] < 0.05)].copy()
    h["cls"] = np.where(np.sign(h["Coefficient.Age"]) * h.betaRatioSignAverage > 0, "aligned", "opposed")
    g = h.groupby("unit").cls.agg(lambda s: "aligned" if (s == "aligned").all() else ("opposed" if (s == "opposed").all() else "mixed"))
    a, o, m = int((g == "aligned").sum()), int((g == "opposed").sum()), int((g == "mixed").sum())
    r = binom(a, o)
    r.update(mixed=m, units=int(len(g)))
    OUT[label] = r
    print(f"[{label}] units {len(g)}: aligned {a} / opposed {o} / mixed {m}; fraction {r['fraction_aligned']:.3f} "
          f"(95% CI {r['ci_low']:.3f}-{r['ci_high']:.3f}), p {r['p']:.3f}")
    return h, g


# ---------------------------------------------------------------- Lehallier 2019 ST1 + ST4
X = DL / "lehallier2019" / "41591_2019_673_MOESM3_ESM.xlsx"
xl = pd.ExcelFile(X)
names = {s.split(" ")[0]: s for s in xl.sheet_names}


def sheet(code):
    d = xl.parse(names[code], header=2)
    return d.loc[:, [c for c in d.columns if not str(c).startswith("Unnamed")]].dropna(subset=["ID"])


leh = sheet("ST1").merge(sheet("ST4")[["ID", "p.Age", "q.Age", "Coefficient.Age"]], on="ID", how="left")
leh["multi"] = leh.UniProt.astype(str).str.contains(r"[ ,;|]")
leh["seq"] = leh.ID.str.split(".").str[1] + "-" + leh.ID.str.split(".").str[2]
# one aptamer per UniProt (smallest q.Age), aptamers that bind more than one UniProt dropped
leh1 = leh[~leh.multi & leh.UniProt.notna()].sort_values(["q.Age", "ID"], kind="mergesort").drop_duplicates("UniProt")
OUT["lehallier"] = {"aptamers": int(len(leh)), "uniprot_single": int(len(leh1)), "uniprot_q05": int((leh1["q.Age"] < 0.05).sum())}
print("Lehallier:", OUT["lehallier"])

# ---------------------------------------------------------------- Open Targets extracts (step 1)
cs = pd.read_parquet(WORK / "pqtl_credsets.parquet")
co = pd.read_parquet(WORK / "pqtl_coloc.parquet")
cs = cs[cs.cis].copy()
ukb = cs[cs.projectId == "UKB_PPP_EUR"].copy()
toks = ukb.traitFromSource.str.split(":")
ukb["uniprot"] = toks.str[1]
ukb["sym"] = toks.str[0]
ukb = ukb[ukb.uniprot.str.fullmatch(UNIPROT, na=False)]
sun = cs[cs.projectId == "Sun_2018"].copy()
parts = sun.traitFromSource.str.split(".")
sun["seq"] = parts.str[1] + "-" + parts.str[2]
OUT["credible_sets"] = {"ukb_cis": int(len(ukb)), "ukb_assays": int(ukb.studyId.nunique()), "sun_cis": int(len(sun))}

fgco = co[co.leftStudyId.str.startswith("FINNGEN_R12_")].copy()
fgco["code"] = fgco.leftStudyId.str.replace("FINNGEN_R12_", "", regex=False)
fgco = fgco[fgco.code.str.match(RX)]

# ---------------------------------------------------------------- discovery: UKB-PPP x FinnGen R12
fg = fgco.merge(ukb[["credibleSetId", "studyId", "uniprot", "sym", "logBayesFactor"]], left_on="rightLocusId", right_on="credibleSetId")
fg = fg.merge(leh1[["UniProt", "ID", "q.Age", "Coefficient.Age"]], left_on="uniprot", right_on="UniProt")
fg["unit"] = fg.studyId
h1, g1 = classify(fg, "discovery")
units = g1.rename("cls").to_frame().join(h1.groupby("unit").agg(
    gene=("sym", "first"), aptamer=("ID", "first"), q_age=("q.Age", "first"), age_coef=("Coefficient.Age", "first"),
    n_coloc=("code", "size"), n_endpoints=("code", "nunique"), endpoints=("code", lambda s: ";".join(sorted(set(s)))),
    max_h4=("h4", "max"), beta_ratio_sign=("betaRatioSignAverage", lambda s: int(np.sign(s.sum())))))
units = units.reset_index().sort_values(["cls", "gene"]).reset_index(drop=True)
units.to_csv(RES / "discovery_proteins.tsv", sep="\t", index=False, float_format="%.6g")
h1.sort_values(["unit", "code", "rightLocusId"])[["sym", "unit", "rightLocusId", "code", "h4", "betaRatioSignAverage", "q.Age",
                                                  "Coefficient.Age", "cls"]].to_csv(RES / "discovery_pairs.tsv", sep="\t", index=False, float_format="%.6g")
gg = h1.groupby("sym").cls.agg(lambda s: "aligned" if (s == "aligned").all() else ("opposed" if (s == "opposed").all() else "mixed"))
OUT["discovery_by_gene"] = {k: int(v) for k, v in gg.value_counts().items()}

# quadrants of the discovery set: direction of the age change x genetic direction
nm = units[units.cls != "mixed"]
OUT["quadrants"] = {
    "rise_aligned": int(((nm.age_coef > 0) & (nm.cls == "aligned")).sum()),
    "rise_opposed": int(((nm.age_coef > 0) & (nm.cls == "opposed")).sum()),
    "fall_aligned": int(((nm.age_coef < 0) & (nm.cls == "aligned")).sum()),
    "fall_opposed": int(((nm.age_coef < 0) & (nm.cls == "opposed")).sum())}
OUT["single_endpoint"] = int((units.n_endpoints == 1).sum())
OUT["quadrants"]["rise"] = OUT["quadrants"]["rise_aligned"] + OUT["quadrants"]["rise_opposed"]
OUT["quadrants"]["fall"] = OUT["quadrants"]["fall_aligned"] + OUT["quadrants"]["fall_opposed"]
print("quadrants:", OUT["quadrants"])

# ---------------------------------------------------------------- second platform: INTERVAL SomaScan, same aptamer
r1 = fgco.merge(sun[["credibleSetId", "studyId", "seq"]], left_on="rightLocusId", right_on="credibleSetId")
# the same single-protein aptamer per UniProt as the primary analysis (leh1), so each protein counts once
r1 = r1.merge(leh1[["seq", "ID", "UniProt", "EntrezGeneSymbol", "q.Age", "Coefficient.Age"]], on="seq")
r1["unit"] = r1.UniProt
h3, g3 = classify(r1, "somascan")
g3.rename("cls").to_frame().join(h3.groupby("unit").agg(gene=("EntrezGeneSymbol", "first"), aptamer=("ID", "first"),
                                                        study=("studyId", "first"))).reset_index() \
    .sort_values("unit").to_csv(RES / "somascan_units.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- second outcome source: GWAS Catalog studies
gc = co[co.leftStudyId.str.startswith("GCST")].copy()
t = gc.leftTrait.fillna("").str.lower().str.replace("non-cancer", "", regex=False)
gc = gc[t.apply(lambda s: any(k in s for k in KW) and not any(e in s for e in EX))]
gc = gc.merge(ukb[["credibleSetId", "studyId", "uniprot", "sym"]], left_on="rightLocusId", right_on="credibleSetId")
gc = gc.merge(leh1[["UniProt", "ID", "q.Age", "Coefficient.Age"]], left_on="uniprot", right_on="UniProt")
# one unit per protein (UniProt): replicate Olink assays of the same protein are pooled, mixed if they disagree
gc["unit"] = gc.uniprot
gc["code"] = gc.leftStudyId + ":" + gc.leftTrait.fillna("")
h2, g2 = classify(gc, "gwas_catalog")
OUT["gwas_catalog"]["assays"] = int(h2.studyId.nunique())
g2.rename("cls").to_frame().join(h2.groupby("unit").agg(gene=("sym", "first"), n_assays=("studyId", "nunique"),
                                                        n_coloc=("code", "size"))).reset_index() \
    .sort_values("unit").to_csv(RES / "gwas_catalog_units.tsv", sep="\t", index=False)
h2.drop_duplicates(["leftStudyId", "leftTrait"]).sort_values("leftStudyId")[["leftStudyId", "leftTrait"]] \
    .to_csv(RES / "gwas_catalog_traits.tsv", sep="\t", index=False)

# agreement between FinnGen and GWAS Catalog classes for proteins non-mixed in both (discovery classes by UniProt)
g1u = h1.groupby("uniprot").cls.agg(lambda s: "aligned" if (s == "aligned").all() else ("opposed" if (s == "opposed").all() else "mixed"))
both = pd.concat([g1u.rename("fg"), g2.rename("gc")], axis=1).dropna()
n_overlap, n_gc_mixed = int(len(both)), int((both.gc == "mixed").sum())   # discovery proteins also in the GWAS Catalog
both = both[(both.fg != "mixed") & (both.gc != "mixed")]
agree = both[both.fg == both.gc]
OUT["fg_gc_agreement"] = {"overlap": n_overlap, "overlap_gc_mixed": n_gc_mixed, "both_nonmixed": int(len(both)),
                          "agree": int(len(agree))}
OUT["agreeing_subset"] = binom(int((agree.fg == "aligned").sum()), int((agree.fg == "opposed").sum()))
print("FinnGen vs GWAS Catalog:", OUT["fg_gc_agreement"], "agreeing subset:", OUT["agreeing_subset"])

# ---------------------------------------------------------------- exploratory subsets of the discovery set
print("--- exploratory")
classify(fg[fg["q.Age"] < 1e-10], "expl_strong_age")
classify(fg[~fg.code.str.match(r"^(I9_|C_STROKE)")], "expl_no_cardiovascular")
classify(fg[~fg.code.str.startswith("C3_")], "expl_no_cancer")
cnt = h1.groupby("unit").agg(ncode=("code", "nunique"),
                             cls=("cls", lambda s: "aligned" if (s == "aligned").all() else ("opposed" if (s == "opposed").all() else "mixed")))
c2 = cnt[(cnt.ncode >= 2) & (cnt.cls != "mixed")].cls.value_counts()
OUT["expl_two_endpoints"] = binom(int(c2.get("aligned", 0)), int(c2.get("opposed", 0)))
print("[expl_two_endpoints]", OUT["expl_two_endpoints"])
# three calls in doubt: CTSH sits beside ADAMTS7, a coronary disease gene; CEACAM1 lies in the CEACAM/PSG gene cluster
# on 19q13; the CNTN2 credible sets also colocalize with red blood cell traits. Every colocalization (h4 >= 0.8, any
# trait) of their cis credible sets is written to results/doubtful_calls.tsv.
DOUBT = ["CTSH", "CEACAM1", "CNTN2"]
classify(fg[~fg.sym.isin(DOUBT)], "expl_minus_doubtful")
dset = ukb[ukb.sym.isin(DOUBT) & ukb.studyId.isin(set(fg.studyId))][["credibleSetId", "sym"]]
dco = co[co.h4 >= 0.8].merge(dset, left_on="rightLocusId", right_on="credibleSetId")
dco.sort_values(["sym", "rightLocusId", "leftStudyId", "leftLocusId"], kind="mergesort")[["sym", "rightLocusId", "leftStudyId", "leftTrait", "h4",
                                                         "betaRatioSignAverage"]] \
    .to_csv(RES / "doubtful_calls.tsv", sep="\t", index=False, float_format="%.6g")
rk = cs[cs.projectId == "UKB_PPP_EUR"].sort_values(["logBayesFactor", "credibleSetId"], ascending=[False, True]).drop_duplicates("studyId")
classify(fg[fg.credibleSetId.isin(set(rk.credibleSetId))], "expl_top_credible_set")

# ---------------------------------------------------------------- base rate: colocalization among age vs non-age proteins
mapped = ukb.merge(leh1[["UniProt", "q.Age"]], left_on="uniprot", right_on="UniProt").drop_duplicates("UniProt")[["UniProt", "q.Age"]]
hit_set = set(fg[(fg.h4 >= 0.8) & (fg.betaRatioSignAverage.abs() == 1)].UniProt)
mapped["hit"] = mapped.UniProt.isin(hit_set)
a = mapped[mapped["q.Age"] < 0.05]
n = mapped[mapped["q.Age"] > 0.5]
tab = [[int(a.hit.sum()), int((~a.hit).sum())], [int(n.hit.sum()), int((~n.hit).sum())]]
orr, p = stats.fisher_exact(tab)
OUT["base_rate"] = {"age_hit": tab[0][0], "age_n": len(a), "nonage_hit": tab[1][0], "nonage_n": len(n), "odds_ratio": orr, "p": p}
print("base rate:", OUT["base_rate"])

# ---------------------------------------------------------------- positive controls: drug targets with known direction
# Expected beta-ratio sign for cardiovascular endpoints (FinnGen codes starting I9_): higher PCSK9 and higher Lp(a)
# raise risk (+1); higher soluble IL-6 receptor (IL6R) lowers it (-1), as in IL-6 signaling blockade.
pc = co[co.leftStudyId.str.startswith("FINNGEN_R12_I9_")].merge(ukb[["credibleSetId", "sym"]], left_on="rightLocusId", right_on="credibleSetId")
pc = pc[pc.sym.isin(["PCSK9", "LPA", "IL6R"]) & (pc.betaRatioSignAverage.abs() == 1)]
ctrl = {}
for g, exp in [("PCSK9", 1), ("LPA", 1), ("IL6R", -1)]:
    x = pc[pc.sym == g]
    ctrl[g] = {"expected_sign": exp, "n_coloc": int(len(x)), "n_expected_sign": int((x.betaRatioSignAverage == exp).sum()),
               "max_h4": float(x.h4.max()) if len(x) else None}
OUT["positive_controls"] = ctrl
print("positive controls:", ctrl)

json.dump(OUT, open(RES / "tally.json", "w"), indent=1, sort_keys=True)
print("wrote", RES / "tally.json")
