#!/usr/bin/env python3
"""Step 4: the DLK1 case. Clock shift, colocalizations, osteoarthritis lookups, allelic series, and lifespan.

  - Per-allele clock shift of the SomaScan DLK1 lead (from step 3) and the DLK1 age model (Lehallier ST4).
  - Colocalizations of the DLK1 credible sets with FinnGen osteoarthritis and with body-size traits (step 1).
  - FinnGen R12 osteoarthritis (any site including primary care, knee, hip) and Pan-UK Biobank (European ancestry;
    phecode 740 osteoarthrosis, ICD-10 M17 knee) at the SomaScan lead, at rs12882815, and at each UKB-PPP (Olink) DLK1
    cis credible-set lead. FinnGen is matched on GRCh38 position and alleles; Pan-UK Biobank on the GRCh37 position
    lifted with the UCSC chain. Wald ratio per SD of plasma DLK1 = beta_outcome / beta_exposure; SE =
    se_outcome / |beta_exposure|; fixed-effect inverse-variance weighting with Cochran's Q.
  - r2 between DLK1 leads (Ensembl REST, 1000 Genomes EUR; cached by 00_fetch_api.py).
  - Parental lifespan (Timmers et al. 2019) at rs12882815.
Writes results/dlk1_lookups.tsv, results/dlk1_wald.tsv, and results/dlk1.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "dlk1-clock-age" / "dl"
WORK = DATA / "dlk1-clock-age" / "work"
OLINK_RS = {1: "rs12881760", 2: "rs7144375", 3: "rs11160601", 4: "rs2400940", 5: "rs565833565", 6: "rs56227773",
            7: "rs28473022", 8: "rs12892787", 9: "rs12890947"}  # as in 00_fetch_api.py
SOMA_RS, TAG_RS, TAG_ID = "rs12881545", "rs12882815", "14_100716805_C_G"
FINNGEN = {"M13_ARTHROSIS_INCLAVO": "osteoarthritis, any site", "M13_ARTHROSIS_KNEE": "knee osteoarthritis",
           "M13_ARTHTROSIS_COX": "hip osteoarthritis"}
PANUKB = {"phecode-740-both_sexes": "osteoarthrosis (phecode 740)", "icd10-M17-both_sexes": "knee arthrosis (ICD-10 M17)"}
OUT = {}

tally = json.load(open(RES / "clock_tally.json"))
OUT["clock"] = tally["named"]["DLK1"]

# ---------------------------------------------------------------- exposures
cs = pd.read_csv(RES / "dlk1_credible_sets.tsv", sep="\t")
var = pd.read_csv(RES / "dlk1_set_variants.tsv", sep="\t")
olink = cs[cs.projectId == "UKB_PPP_EUR"].sort_values("signal").reset_index(drop=True)
soma = cs[(cs.projectId == "Sun_2018") & (cs.signal == 1)].iloc[0]
if soma.leadVariantId != OUT["clock"]["lead"]:
    raise SystemExit("SomaScan DLK1 lead differs between steps 1 and 3")
OUT["olink_signals"] = {int(r.signal): {"lead": r.leadVariantId, "rsid": OLINK_RS[int(r.signal)], "beta": float(r.reportedBeta),
                                        "se": float(r.reportedStandardError), "p": float(r.p), "eaf": float(r.effectAlleleFrequency)}
                        for r in olink.itertuples()}
OUT["somascan_signals"] = int((cs.projectId == "Sun_2018").sum())
tag = var[(var.variantId == TAG_ID) & (var.projectId == "Sun_2018") & (var.signal == 1)]
if len(tag) != 1:
    raise SystemExit("rs12882815 not in the top SomaScan DLK1 credible set")
OUT["tag_in_somascan_set"] = {"beta": float(tag.reportedBeta.iloc[0]), "pip": float(tag.posteriorProbability.iloc[0]),
                              "n_variants_in_set": int(((var.projectId == "Sun_2018") & (var.signal == 1)).sum())}

# ---------------------------------------------------------------- Lehallier age model for the DLK1 aptamer
xl = pd.ExcelFile(DL / "lehallier2019" / "41591_2019_673_MOESM3_ESM.xlsx")
names = {s.split(" ")[0]: s for s in xl.sheet_names}
st4 = xl.parse(names["ST4"], header=2)
a = st4[st4.ID == OUT["clock"]["aptamer"]].iloc[0]
OUT["lehallier_age"] = {"q": float(a["q.Age"]), "coef": float(a["Coefficient.Age"])}

# ---------------------------------------------------------------- colocalizations
co = pd.read_csv(RES / "dlk1_coloc.tsv", sep="\t")
OUT["coloc_oa"] = {f"{r.projectId}|{int(r.signal)}": {"h4": float(r.h4), "sign": float(r.betaRatioSignAverage)}
                   for r in co[co.leftStudyId == "FINNGEN_R12_M13_ARTHROSIS_INCLAVO"].itertuples()}
body = {"height": "GCST90479637", "weight_finngen": "FINNGEN_R12_WEIGHT_IRN", "lean_mass": "GCST90000025",
        "platelets": "GCST008039"}
OUT["coloc_other"] = {k: {f"{r.projectId}|{int(r.signal)}": {"h4": float(r.h4), "sign": float(r.betaRatioSignAverage)}
                          for r in co[(co.leftStudyId == s) & (co.signal == 1)].itertuples()} for k, s in body.items()}

# ---------------------------------------------------------------- outcome lookups
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t")
OUT["finngen_counts"] = {r.phenocode: {"cases": int(r.num_cases), "controls": int(r.num_controls)}
                         for r in man[man.phenocode.isin(list(FINNGEN))].itertuples()}
fg = {e: pd.read_csv(DL / "finngen" / f"finngen_R12_{e}_dlk1.tsv", sep="\t", dtype={"#chrom": str}) for e in FINNGEN}
pan = {p: pd.read_csv(DL / "panukbb" / f"{p}_dlk1.tsv", sep="\t", dtype={"chr": str},
                      usecols=["chr", "pos", "ref", "alt", "beta_EUR", "se_EUR", "neglog10_pval_EUR"]) for p in PANUKB}
lifted = pd.read_csv(WORK / "lifted.tsv", sep="\t", dtype={"chr37": str}).set_index("variantId")


def finngen(e, vid, rsid):
    c, p, ref, alt = vid.split("_")
    r = fg[e][(fg[e].pos == int(p)) & (fg[e].ref == ref) & (fg[e].alt == alt)]
    if len(r) != 1:
        raise SystemExit(f"FinnGen {e}: {vid} not found once")
    if rsid not in str(r.rsids.iloc[0]).split(","):
        raise SystemExit(f"FinnGen {e}: {vid} is {r.rsids.iloc[0]}, expected {rsid}")
    return float(r.beta.iloc[0]), float(r.sebeta.iloc[0]), float(r.pval.iloc[0])


def panukb(p, vid):
    ref, alt = vid.split("_")[2:]
    pos = lifted.at[vid, "pos37"]
    r = pan[p][(pan[p].pos == int(pos)) & (pan[p].ref == ref) & (pan[p].alt == alt)]
    if len(r) != 1:
        return None
    return float(r.beta_EUR.iloc[0]), float(r.se_EUR.iloc[0]), float(10 ** -r.neglog10_pval_EUR.iloc[0])


rows = []
probes = [("SomaScan lead", soma.leadVariantId, SOMA_RS, float(soma.reportedBeta)),
          ("rs12882815", TAG_ID, TAG_RS, float(tag.reportedBeta.iloc[0]))] + \
         [(f"Olink signal {k}", v["lead"], v["rsid"], v["beta"]) for k, v in OUT["olink_signals"].items()]
for name, vid, rsid, bexp in probes:
    for e, lab in FINNGEN.items():
        b, se, p = finngen(e, vid, rsid)
        rows.append(dict(probe=name, variant=vid, rsid=rsid, beta_exp=bexp, source="FinnGen R12", outcome=e, label=lab,
                         beta=b, se=se, p=p))
    for pp, lab in PANUKB.items():
        h = panukb(pp, vid)
        if h is None:
            print(f"WARNING: {vid} ({name}) not found in Pan-UK Biobank {pp}")
            continue
        rows.append(dict(probe=name, variant=vid, rsid=rsid, beta_exp=bexp, source="Pan-UK Biobank", outcome=pp, label=lab,
                         beta=h[0], se=h[1], p=h[2]))
L = pd.DataFrame(rows)
L["wald"] = L.beta / L.beta_exp
L["wald_se"] = L.se / L.beta_exp.abs()
L.to_csv(RES / "dlk1_lookups.tsv", sep="\t", index=False, float_format="%.6g")
OUT["lookups"] = {f"{r.probe}|{r.outcome}": {"beta": r.beta, "se": r.se, "p": r.p, "wald": r.wald, "wald_se": r.wald_se}
                  for r in L.itertuples()}


def ivw(d):
    w = 1 / d.wald_se ** 2
    b = float((w * d.wald).sum() / w.sum())
    se = float(np.sqrt(1 / w.sum()))
    q = float((w * (d.wald - b) ** 2).sum())
    return {"k": int(len(d)), "ivw": b, "se": se, "p": float(2 * stats.norm.sf(abs(b / se))), "Q": q,
            "p_Q": float(stats.chi2.sf(q, len(d) - 1)), "n_negative": int((d.wald < 0).sum()),
            "n_negative_p05": int(((d.wald < 0) & (d.p < 0.05)).sum()), "n_positive_p05": int(((d.wald > 0) & (d.p < 0.05)).sum())}


W = L[L.probe.str.startswith("Olink")]
OUT["ivw"] = {o: ivw(g) for o, g in W.groupby("outcome")}
W.to_csv(RES / "dlk1_wald.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- LD
ld = {}
for f in sorted((DL / "api").glob("ld_*.json")):
    j = json.load(open(f))
    a_, b_ = f.stem.split("_")[1:]
    if not j:
        # Ensembl returns an empty list when it reports no r2 for the pair (no value at or above its reporting
        # floor, or a variant absent from the panel); kept as None and never read as r2 = 0
        print(f"WARNING: Ensembl LD returned no r2 for {a_} and {b_} ({f.name}); recorded as None", file=sys.stderr)
    ld[f"{a_}|{b_}"] = float(j[0]["r2"]) if j else None
OUT["ld_r2"] = ld

# ---------------------------------------------------------------- parental lifespan at rs12882815
tm = pd.read_csv(WORK / "timmers_rows.tsv", sep="\t", dtype={"chr": str})
pos37 = int(lifted.at[TAG_ID, "pos37"])
t = tm[(tm.chr == "14") & (tm.pos == pos37)]
if len(t) != 1 or {t.a1.iloc[0], t.a0.iloc[0]} != {"C", "G"}:
    raise SystemExit("rs12882815 not found once in Timmers")
OUT["timmers_tag"] = {"pos37": pos37, "a1": t.a1.iloc[0], "beta1": float(t.beta1.iloc[0]), "se": float(t.se.iloc[0]),
                      "p": float(t.p.iloc[0]), "beta_G": float(t.beta1.iloc[0]) * (1 if t.a1.iloc[0] == "G" else -1)}

json.dump(OUT, open(RES / "dlk1.json", "w"), indent=1, sort_keys=True, default=float)
pd.set_option("display.width", 250)
print(L[["probe", "rsid", "beta_exp", "outcome", "beta", "se", "p", "wald", "wald_se"]].to_string())
print(json.dumps(OUT["ivw"], indent=1))
print("LD:", ld, "\nTimmers:", OUT["timmers_tag"], "\nage:", OUT["lehallier_age"], "\ntag:", OUT["tag_in_somascan_set"])
print("coloc OA:", OUT["coloc_oa"], "\nother:", OUT["coloc_other"])
