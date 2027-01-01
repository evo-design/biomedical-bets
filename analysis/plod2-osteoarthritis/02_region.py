"""The PLOD2 region in FinnGen: single-variant associations, fine-mapping, plasma PLOD2 QTLs, and a mediation check.

    python3 -I analysis/plod2-osteoarthritis/02_region.py

Inputs (region chr3:145.80-146.35 Mb, GRCh38): FinnGen R12 summary statistics for five osteoarthritis endpoints, FinnGen
R12 SuSiE fine-mapping for three, FinnGen R10 SomaScan protein QTLs for the PLOD2 aptamer seq.6923.1, and GWAS
Catalog rows for two common PLOD2 protein QTLs. Writes results/region.json, results/region_assoc.tsv,
results/region_pqtl.tsv and results/susie_cs.tsv.

Mediation check (exploratory): if lower circulating PLOD2 carried the
protective effect, the effect of the stop-gained haplotype on osteoarthritis per SD of plasma PLOD2 (Wald ratio) would
predict an osteoarthritis effect for any variant that shifts plasma PLOD2. The common variant rs6801418 raises plasma
PLOD2 in a large SomaScan study (GWAS Catalog row); we compare its predicted and observed osteoarthritis effects.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "plod2-osteoarthritis"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(parents=True, exist_ok=True)

ENDPOINTS = ["M13_ARTHROSIS_INCLAVO", "M13_ARTHROSIS", "M13_ARTHTROSIS_COX", "M13_ARTHROSIS_KNEE",
             "M13_ARTHTROSIS_COX_PRIM_HIPSURG"]
VARS = {  # position -> role
    146110290: "stop",          # rs201501322, PLOD2 p.Ser166Ter
    145879807: "intergenic",    # rs181138434, rare variant on the same haplotype, 230 kb upstream
    146276204: "rare_3",        # rare variant in the SuSiE credible set
    146019634: "rare_4",        # rare variant in the knee credible set
    146097144: "common_risk",   # rs374353280, common osteoarthritis-risk allele (about 6%)
    146115445: "rs6801418",     # common PLOD2 protein QTL (Pietzner et al. 2021)
    146133737: "rs1707473",     # common PLOD2 protein QTL in cerebrospinal fluid (Western et al. 2024)
}
STOP = 146110290

# ------------------------------------------------------------------ single-variant associations
rows = []
for e in ENDPOINTS:
    d = pd.read_csv(DL / "finngen_r12" / f"region_{e}.tsv", sep="\t")
    d = d.rename(columns={"#chrom": "chrom"})
    d["endpoint"] = e
    rows.append(d)
A = pd.concat(rows, ignore_index=True)
A = A.sort_values(["endpoint", "pos", "alt"]).reset_index(drop=True)
A[["endpoint", "chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt",
   "af_alt_cases", "af_alt_controls"]].to_csv(OUT / "region_assoc.tsv", sep="\t", index=False, float_format="%.6g")
res = {"assoc": {}}
for pos, role in VARS.items():
    s = A[A.pos == pos]
    if s.empty:
        print(f"WARNING: no FinnGen association row at {pos} ({role})", file=sys.stderr)
        continue
    res["assoc"][role] = {}
    for _, r in s.iterrows():
        res["assoc"][role][r.endpoint] = {
            "pos": int(r.pos), "ref": r.ref, "alt": r.alt, "rsid": r.rsids, "beta": float(r.beta),
            "se": float(r.sebeta), "p": float(r.pval), "OR": math.exp(r.beta), "af": float(r.af_alt),
            "af_cases": float(r.af_alt_cases), "af_controls": float(r.af_alt_controls),
            "beta_lo": float(r.beta - 1.96 * r.sebeta), "beta_hi": float(r.beta + 1.96 * r.sebeta)}
st = res["assoc"]["stop"]["M13_ARTHROSIS_INCLAVO"]
res["stop_af_ratio_cases_controls"] = st["af_cases"] / st["af_controls"]
# Lead variant of the region for each endpoint.
res["lead"] = {}
for e in ENDPOINTS:
    s = A[A.endpoint == e].sort_values("pval").iloc[0]
    res["lead"][e] = {"pos": int(s.pos), "rsid": s.rsids, "p": float(s.pval), "af": float(s.af_alt)}

# ------------------------------------------------------------------ SuSiE credible sets
cs_rows = []
res["susie"] = {}
for e in ["M13_ARTHROSIS", "M13_ARTHTROSIS_COX", "M13_ARTHROSIS_KNEE"]:
    S = pd.read_csv(DL / "finngen_r12" / f"susie_{e}.tsv", sep="\t", usecols=range(16))
    S = S[S.position.between(145800000, 146350000)]
    stop = S[S.position == STOP]
    if stop.empty:
        raise SystemExit(f"ERROR: stop-gained variant absent from SuSiE output for {e}")
    cs = int(stop.cs.iloc[0])
    members = S[S.cs == cs].sort_values("prob", ascending=False)
    for _, r in members.iterrows():
        cs_rows.append({"endpoint": e, "cs": cs, "pos": int(r.position), "variant": r.v, "maf": float(r.maf),
                        "pip": float(r.prob), "p": float(r.p)})
    res["susie"][e] = {
        "stop_cs": cs, "n_cs_members": int(len(members)), "stop_pip": float(stop.prob.iloc[0]),
        "lead_pos": int(members.position.iloc[0]), "lead_pip": float(members.prob.iloc[0]),
        "pips": {VARS.get(int(p), str(int(p))): float(q) for p, q in zip(members.position, members.prob)},
        "cs_max_maf": float(members.maf.max())}
    # credible set of the common risk variant rs374353280 (-1 = in no credible set)
    cr = S[S.position == 146097144]
    if cr.empty:
        raise SystemExit(f"ERROR: rs374353280 absent from SuSiE output for {e}")
    res["susie"][e]["common_risk_cs"] = int(cr.cs.iloc[0])
    res["susie"][e]["common_risk_pip"] = float(cr.prob.iloc[0])
pd.DataFrame(cs_rows).sort_values(["endpoint", "pip"], ascending=[True, False]).to_csv(
    OUT / "susie_cs.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ plasma PLOD2 QTLs (FinnGen SomaScan, seq.6923.1)
pm = pd.read_csv(DL / "somascan_r10" / "probe_map.tsv", sep="\t")
apt = pm[pm.AptName == "seq.6923.1"]
if apt.empty or apt.geneName.iloc[0] != "PLOD2":
    raise SystemExit("ERROR: seq.6923.1 is not mapped to PLOD2 in the probe map")
Q = pd.read_csv(DL / "somascan_r10" / "region_seq.6923.1.tsv", sep="\t")
Q = Q.sort_values(["POS", "ALT"]).reset_index(drop=True)
Q.to_csv(OUT / "region_pqtl.tsv", sep="\t", index=False, float_format="%.6g")
res["pqtl"] = {"n": int(Q.N.max()), "aptamer": "seq.6923.1"}
for pos, role in VARS.items():
    s = Q[Q.POS == pos]
    if s.empty:
        print(f"WARNING: no SomaScan row at {pos} ({role})", file=sys.stderr)
        continue
    r = s.iloc[0]
    res["pqtl"][role] = {"ref": r.REF, "alt": r.ALT, "af": float(r.ALT_FREQ), "beta": float(r.BETA),
                         "se": float(r.SE), "p": float(r.P), "n": int(r.N),
                         "carriers_est": float(2 * r.ALT_FREQ * r.N),
                         "beta_lo": float(r.BETA - 1.96 * r.SE), "beta_hi": float(r.BETA + 1.96 * r.SE)}
top = Q.sort_values("P").head(5)
res["pqtl"]["top5"] = [{"pos": int(a), "af": float(b), "beta": float(c), "p": float(d)}
                       for a, b, c, d in zip(top.POS, top.ALT_FREQ, top.BETA, top.P)]
rare_low = Q[(Q.ALT_FREQ < 0.01) & (Q.P < 0.01)]
res["pqtl"]["n_rare_p01"] = int(len(rare_low))

# ------------------------------------------------------------------ mediation check (exploratory)
gc = json.load(open(DL / "gwas_catalog" / "rs6801418.json"))["_embedded"]["associations"]
gc = [a for a in gc if "PLOD2" in " ".join(a["reported_trait"]) or "dioxygenase 2" in " ".join(a["reported_trait"])
      or "Procollagen" in " ".join(a["reported_trait"])]
if len(gc) != 1:
    raise SystemExit(f"ERROR: expected one GWAS Catalog PLOD2 protein row for rs6801418, got {len(gc)}")
g = gc[0]
eff_allele = g["snp_allele"][0]["effect_allele"]
beta_txt = g["beta"]
gb = float(beta_txt.split()[0]) * (-1 if "decrease" in beta_txt else 1)
lo, hi = [float(x) for x in g["range"].strip("[]").split("-")]
gse = (hi - lo) / (2 * 1.96)
res["gwascat_rs6801418"] = {"effect_allele": eff_allele, "beta": gb, "ci_lo": lo, "ci_hi": hi, "p": g["p_value"],
                            "pubmed": g["pubmed_id"], "accession": g["accession_id"], "first_author": g["first_author"]}
gc2 = json.load(open(DL / "gwas_catalog" / "rs1707473.json"))["_embedded"]["associations"]
gc2 = [a for a in gc2 if "dioxygenase 2" in " ".join(a["reported_trait"])]
if gc2:
    b2 = gc2[0]
    res["gwascat_rs1707473"] = {"effect_allele": b2["snp_allele"][0]["effect_allele"],
                                "beta": float(b2["beta"].split()[0]) * (-1 if "decrease" in b2["beta"] else 1),
                                "p": b2["p_value"], "pubmed": b2["pubmed_id"], "first_author": b2["first_author"]}

# Wald ratio of the stop-gained haplotype: all-osteoarthritis log-odds (LoF burden estimate, 01_finngen_lof.py) per SD
# of plasma PLOD2 (FinnGen SomaScan), with a delta-method SE.
lof = json.load(open(OUT / "lof.json"))
bo = lof["endpoints"]["M13_ARTHROSIS_INCLAVO"]["beta"]
so = lof["endpoints"]["M13_ARTHROSIS_INCLAVO"]["se"]
bp = res["pqtl"]["stop"]["beta"]
sp = res["pqtl"]["stop"]["se"]
ratio = bo / bp
ratio_se = abs(ratio) * math.sqrt((so / bo) ** 2 + (sp / bp) ** 2)
# rs6801418 in FinnGen, oriented to the GWAS Catalog effect allele.
r = res["assoc"]["rs6801418"]["M13_ARTHROSIS_INCLAVO"]
sign = 1 if r["alt"] == eff_allele else (-1 if r["ref"] == eff_allele else None)
if sign is None:
    raise SystemExit(f"ERROR: GWAS Catalog effect allele {eff_allele} not in FinnGen alleles {r['ref']}/{r['alt']}")
obs, obs_se = sign * r["beta"], r["se"]
pred = ratio * gb
pred_se = math.sqrt((ratio_se * gb) ** 2 + (ratio * gse) ** 2)
diff = pred - obs
z_obs_only = diff / obs_se
z_full = diff / math.sqrt(pred_se ** 2 + obs_se ** 2)
# FinnGen's own SomaScan estimate for rs6801418, oriented to the same allele.
q = res["pqtl"]["rs6801418"]
qsign = 1 if q["alt"] == eff_allele else -1
fg_pq = qsign * q["beta"]
res["mediation"] = {
    "ratio_logodds_per_sd": ratio, "ratio_se": ratio_se,
    "rs6801418_effect_allele": eff_allele,
    "rs6801418_plasma_beta_external": gb, "rs6801418_plasma_se_external": gse,
    "rs6801418_oa_beta_obs": obs, "rs6801418_oa_se": obs_se,
    "rs6801418_oa_obs_lo": obs - 1.96 * obs_se, "rs6801418_oa_obs_hi": obs + 1.96 * obs_se,
    "rs6801418_oa_p": r["p"],
    "rs6801418_oa_pred": pred, "rs6801418_oa_pred_se": pred_se,
    "rs6801418_oa_pred_lo": pred - 1.96 * pred_se, "rs6801418_oa_pred_hi": pred + 1.96 * pred_se,
    "rs6801418_oa_pred_OR": math.exp(pred),
    "z_obs_se_only": z_obs_only, "z_full": z_full, "p_full": 2 * norm.sf(abs(z_full)),
    "rs6801418_plasma_beta_finngen": fg_pq, "rs6801418_plasma_se_finngen": q["se"], "rs6801418_plasma_p_finngen": q["p"],
    "finngen_vs_external_z": (gb - fg_pq) / math.sqrt(gse ** 2 + q["se"] ** 2),
}
# The same check with the plasma effect of the intergenic lead (rs181138434) in place of the stop-gain's, since
# fine-mapping favours it.
bi, si = res["pqtl"]["intergenic"]["beta"], res["pqtl"]["intergenic"]["se"]
ri = bo / bi
ri_se = abs(ri) * math.sqrt((so / bo) ** 2 + (si / bi) ** 2)
pi_ = ri * gb
pi_se = math.sqrt((ri_se * gb) ** 2 + (ri * gse) ** 2)
zi = (pi_ - obs) / math.sqrt(pi_se ** 2 + obs_se ** 2)
res["mediation"]["intergenic"] = {"ratio_logodds_per_sd": ri, "ratio_se": ri_se, "rs6801418_oa_pred": pi_,
                                  "rs6801418_oa_pred_se": pi_se, "z_full": zi, "p_full": 2 * norm.sf(abs(zi))}
json.dump(res, open(OUT / "region.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res["susie"], indent=1))
print(json.dumps({k: v for k, v in res["pqtl"].items() if k in ("stop", "intergenic", "rare_4", "common_risk", "rs6801418")}, indent=1))
print(json.dumps(res["mediation"], indent=1))
print("lead:", res["lead"])
