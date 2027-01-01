"""Step 2: do VWA1's other cis-pQTL signals carry the IBD effects that the colocalising signal predicts?

For each UKB-PPP VWA1 cis credible set, take its lead variant and
  - its fine-mapped (SuSiE-inf posterior) effect on plasma VWA1 from Open Targets, converted from per standard
    deviation of the genotype to per allele with the UKB-PPP European allele frequency (01_coloc.py), its marginal
    UKB-PPP effect (Loya et al. 2025) and its SomaScan effects (Fenland, AGES), all for the FinnGen ALT allele;
  - its IBD effect in four outcome datasets: FinnGen R12 K11_IBD_STRICT, Pan-UKBB phecode 555 (European ancestry),
    a UK Biobank-based IBD meta-analysis (Shigesi et al. 2025) and a multi-ancestry IBD GWAS (Liu et al. 2023).
Wald ratio r = IBD effect / pQTL effect, SE = IBD SE / |pQTL effect| (first order; fine-mapped effects carry no SE).
Second-order sensitivity: SE2 = sqrt(SE^2 + r^2 * rel^2), where rel is the relative error of the pQTL effect. For the
fine-mapped effects, rel is approximated by 1/|z| of the lead's P value in the Open Targets record (the marginal
association in the fine-mapping data; P values below the floating-point floor give a slightly larger rel). For the
colocalising lead this exceeds the error implied by its SuSiE-inf Bayes factor (1/sqrt(2 logBF)); where signals
overlap it may understate the error of a conditional effect. For the marginal effects, rel = SE/|b|.
Ratio-difference test against the colocalising set: z = (r_i - r_lead) / sqrt(se_i^2 + se_lead^2); an instrument is
"strong" if its pQTL effect is at least twice the colocalising set's, and |z| > 3 counts as inconsistent (exploratory
in FinnGen; the same rule is applied unchanged to the other three outcome datasets). Also: the fixed-ratio
variant z = (observed - r_lead * b_pQTL) / SE_observed, the marginal-frame version, predicted IBD effects,
inverse-variance-weighted (IVW) ratios with Cochran's Q, Ensembl VEP consequences, and the same ratio-difference
test for MXRA8's other cis credible sets against its colocalising set (a contrast at the same locus).

Writes results/instruments.tsv, results/zdiff.tsv and results/instruments.json.
"""
import json
import math

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

from common import API, RES, load_finngen, load_gwascat, load_panukbb, lookup, ot_credible_sets, write_json

fg = load_finngen()
fgd = fg.rename(columns={"alt": "ea", "ref": "oa", "beta": "b", "sebeta": "se", "pval": "p", "af_alt": "eaf"})
IBD = {"FinnGen": fgd, "Pan-UKBB": load_panukbb(), "Shigesi 2025": load_gwascat("Shigesi"),
       "Liu 2023": load_gwascat("Liu")}
PQ = {"UKB-PPP VWA1": load_gwascat("VWA1"), "UKB-PPP MXRA8": load_gwascat("MXRA8"),
      "Fenland VWA1": load_gwascat("Fenland"), "AGES VWA1": load_gwascat("AGES")}
coloc = json.loads((RES / "coloc.json").read_text())
cs = pd.read_csv(RES / "coloc_credible_sets.tsv", sep="\t")
out = {}


def analyse(gene, lead_vid, marg_key):
    sets = cs[(cs.gene == gene)].copy()
    rows = []
    for s in sets.itertuples():
        _, pos, ref, alt = s.lead.split("_")
        pos = int(pos)
        rec = dict(gene=gene, lead=s.lead, rsid=s.lead_rsid, cs_index=s.cs_index, b_post=s.lead_beta,
                   pqtl_p_ot=s.lead_p, colocalising=(s.lead == lead_vid))
        for k, d in PQ.items():
            if gene == "MXRA8" and k in ("Fenland VWA1", "AGES VWA1"):
                continue
            q = lookup(d, pos, ref, alt)
            rec[f"{k}|b"], rec[f"{k}|se"], rec[f"{k}|p"] = (q["b"], q["se"], q["p"]) if q else (np.nan,) * 3
        for k, d in IBD.items():
            q = lookup(d, pos, ref, alt)
            rec[f"{k}|b"], rec[f"{k}|se"], rec[f"{k}|p"] = (q["b"], q["se"], q["p"]) if q else (np.nan,) * 3
        rows.append(rec)
    T = pd.DataFrame(rows)
    # relative errors of the pQTL effects (second-order sensitivity)
    T["rel_post"] = 1 / norm.isf(T.pqtl_p_ot / 2)
    T["rel_marg"] = T[f"{marg_key}|se"] / T[f"{marg_key}|b"].abs()
    # ratios
    for k in IBD:
        T[f"{k}|r_post"] = T[f"{k}|b"] / T.b_post
        T[f"{k}|se_post"] = T[f"{k}|se"] / T.b_post.abs()
        T[f"{k}|r_marg"] = T[f"{k}|b"] / T[f"{marg_key}|b"]
        T[f"{k}|se_marg"] = T[f"{k}|se"] / T[f"{marg_key}|b"].abs()
        for tag in ("post", "marg"):
            T[f"{k}|se2_{tag}"] = np.sqrt(T[f"{k}|se_{tag}"] ** 2 + (T[f"{k}|r_{tag}"] * T[f"rel_{tag}"]) ** 2)
    return T


def zdiff_table(T, gene, marg_key, lead_vid, r_lead_override=None):
    L = T[T.lead == lead_vid].iloc[0]
    rows = []
    for _, x in T[T.lead != lead_vid].iterrows():
        for k in IBD:
            if np.isnan(x[f"{k}|b"]) or np.isnan(L[f"{k}|b"]):
                continue
            for frame, bcol in [("fine-mapped", "b_post"), ("marginal", f"{marg_key}|b")]:
                tag = "post" if frame == "fine-mapped" else "marg"
                r_i, se_i = x[f"{k}|r_{tag}"], x[f"{k}|se_{tag}"]
                r_l, se_l = L[f"{k}|r_{tag}"], L[f"{k}|se_{tag}"]
                se2_i, se2_l = x[f"{k}|se2_{tag}"], L[f"{k}|se2_{tag}"]
                if r_lead_override is not None and frame == "fine-mapped" and k == "FinnGen":
                    r_l, se_l = r_lead_override
                    se2_l = np.nan
                z = (r_i - r_l) / math.sqrt(se_i ** 2 + se_l ** 2)
                z2 = (r_i - r_l) / math.sqrt(se2_i ** 2 + se2_l ** 2)
                pred = r_l * x[bcol]
                zfix = (x[f"{k}|b"] - pred) / x[f"{k}|se"]
                strong = abs(x[bcol]) >= 2 * abs(L[bcol])
                rows.append(dict(gene=gene, instrument=x["rsid"], lead=x["lead"], dataset=k, frame=frame,
                                 b_pqtl=x[bcol], b_pqtl_lead=L[bcol], strong=strong, r=r_i, se=se_i, r_lead=r_l,
                                 se_lead=se_l, z_diff=z, inconsistent=bool(strong and abs(z) > 3),
                                 se2=se2_i, se2_lead=se2_l, z_diff2=z2,
                                 ibd_b=x[f"{k}|b"], ibd_se=x[f"{k}|se"], ibd_p=x[f"{k}|p"], predicted=pred,
                                 z_fixed_ratio=zfix))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- VWA1
vc = coloc["cs"]["vwa1_coloc"]
TV = analyse("VWA1", vc["lead"], "UKB-PPP VWA1")
if vc["top"] != vc["lead"]:
    raise RuntimeError("the colocalising VWA1 set's top shared variant is not its lead; ratio definition differs")
ZV = zdiff_table(TV, "VWA1", "UKB-PPP VWA1", vc["lead"])

# ---------------------------------------------------------------- MXRA8 contrast (colocalising ratio at its top)
mc = coloc["cs"]["mxra8_coloc"]
TM = analyse("MXRA8", mc["lead"], "UKB-PPP MXRA8")
# For MXRA8 the top shared variant differs from the set lead, so the colocalising ratio and its SE are taken at the
# top variant in every IBD dataset (recomputed here), with the fine-mapped effect of that variant.
_, tp, tr, ta = mc["top"].split("_")
mtop = {}
for k, d in IBD.items():
    q = lookup(d, int(tp), tr, ta)
    mtop[k] = None if q is None else (q["b"] / mc["pqtl_beta"], q["se"] / abs(mc["pqtl_beta"]))
for k in IBD:
    if mtop[k] is not None:
        TM.loc[TM.lead == mc["lead"], f"{k}|r_post"] = mtop[k][0]
        TM.loc[TM.lead == mc["lead"], f"{k}|se_post"] = mtop[k][1]
        TM.loc[TM.lead == mc["lead"], f"{k}|se2_post"] = np.nan   # no second-order error at the MXRA8 top variant
ZM = zdiff_table(TM, "MXRA8", "UKB-PPP MXRA8", mc["lead"])
ZM = ZM[ZM.frame == "fine-mapped"]

T = pd.concat([TV, TM], ignore_index=True)
T.sort_values(["gene", "pqtl_p_ot"]).to_csv(RES / "instruments.tsv", sep="\t", index=False, float_format="%.8g")
Z = pd.concat([ZV, ZM], ignore_index=True).sort_values(["gene", "frame", "instrument", "dataset"])
Z.to_csv(RES / "zdiff.tsv", sep="\t", index=False, float_format="%.6g")
print(TV[["rsid", "b_post", "UKB-PPP VWA1|b", "UKB-PPP VWA1|se", "FinnGen|b", "FinnGen|p"]].to_string())
print(Z[["gene", "instrument", "dataset", "frame", "strong", "r", "se", "r_lead", "se_lead", "z_diff",
         "z_fixed_ratio", "inconsistent"]].to_string())

# ---------------------------------------------------------------- summaries
post = ZV[ZV.frame == "fine-mapped"]
strong = post[post.strong]
out["zdiff_post"] = {f"{r.instrument}|{r.dataset}": dict(z=r.z_diff, z_fixed=r.z_fixed_ratio, ibd_b=r.ibd_b,
                                                         ibd_se=r.ibd_se, ibd_p=r.ibd_p, predicted=r.predicted,
                                                         strong=bool(r.strong), r=r.r, se=r.se, r_lead=r.r_lead,
                                                         se_lead=r.se_lead)
                     for r in post.itertuples()}
out["zdiff_marg"] = {f"{r.instrument}|{r.dataset}": dict(z=r.z_diff, strong=bool(r.strong))
                     for r in ZV[ZV.frame == "marginal"].itertuples()}
out["strong_instruments"] = sorted(strong.instrument.unique().tolist())
out["strong_abs_z_min"] = float(strong.z_diff.abs().min())
out["strong_abs_z_max"] = float(strong.z_diff.abs().max())
out["strong_n_inconsistent"] = int(strong.inconsistent.sum())
out["strong_n_tests"] = int(len(strong))
weak = post[~post.strong]
out["weak_instruments"] = sorted(weak.instrument.unique().tolist())
out["weak_abs_z_min"] = float(weak.z_diff.abs().min())
out["weak_abs_z_max"] = float(weak.z_diff.abs().max())
fixed = post[post.dataset.isin(["FinnGen", "Pan-UKBB"])]
out["fixed_ratio_abs_z_strong_min"] = float(fixed[fixed.strong].z_fixed_ratio.abs().min())
out["fixed_ratio_abs_z_strong_max"] = float(fixed[fixed.strong].z_fixed_ratio.abs().max())
mg = ZV[ZV.frame == "marginal"]
out["marg_abs_z_min"] = float(mg.z_diff.abs().min())
out["marg_abs_z_max"] = float(mg.z_diff.abs().max())
out["marg_all_strong"] = bool(mg.strong.all())
# second-order sensitivity (errors of the pQTL effects included)
out["strong2_abs_z_min"] = float(strong.z_diff2.abs().min())
out["strong2_abs_z_max"] = float(strong.z_diff2.abs().max())
out["strong2_n_beyond3"] = int((strong.z_diff2.abs() > 3).sum())
out["strong2_n_beyond2"] = int((strong.z_diff2.abs() > 2).sum())
out["weak2_abs_z_min"] = float(weak.z_diff2.abs().min())
out["weak2_abs_z_max"] = float(weak.z_diff2.abs().max())
out["marg2_abs_z_min"] = float(mg.z_diff2.abs().min())
out["marg2_abs_z_max"] = float(mg.z_diff2.abs().max())
out["lead_rel_post"] = float(TV.loc[TV.colocalising, "rel_post"].iloc[0])
out["lead_se2_post_finngen"] = float(TV.loc[TV.colocalising, "FinnGen|se2_post"].iloc[0])
out["zdiff2_post"] = {f"{r.instrument}|{r.dataset}": dict(z2=r.z_diff2, se2=r.se2, se2_lead=r.se2_lead)
                      for r in post.itertuples()}

inst = {}
for r in TV.itertuples(index=False):
    r = dict(zip(TV.columns, r))
    inst[r["rsid"]] = {k.replace("|", "_").replace(" ", "_").replace("-", "_"): v for k, v in r.items()
                       if k not in ("gene",)}
    inst[r["rsid"]]["z_marg_vwa1"] = r["UKB-PPP VWA1|b"] / r["UKB-PPP VWA1|se"]
    inst[r["rsid"]]["fold_vs_coloc_post"] = abs(r["b_post"]) / abs(vc["lead_beta"])
out["vwa1_instruments"] = inst

# IVW over all VWA1 cis sets (FinnGen, fine-mapped frame) and without the colocalising set
def ivw(r, se):
    w = 1 / se ** 2
    b = np.sum(w * r) / np.sum(w)
    s = 1 / math.sqrt(np.sum(w))
    q = float(np.sum(w * (r - b) ** 2))
    return dict(b=b, se=s, p=2 * norm.sf(abs(b / s)), Q=q, Q_p=float(chi2.sf(q, len(r) - 1)), n=int(len(r)))
r_all, se_all = TV["FinnGen|r_post"].values, TV["FinnGen|se_post"].values
keep = ~TV.colocalising.values
out["ivw_finngen_all"] = ivw(r_all, se_all)
out["ivw_finngen_without_coloc"] = ivw(r_all[keep], se_all[keep])
out["ivw2_finngen_all"] = ivw(r_all, TV["FinnGen|se2_post"].values)

# Ensembl VEP: most severe consequence of each VWA1 lead and whether any VWA1 transcript consequence is missense
vep = {}
for rs in TV.rsid:
    d = json.loads((API / f"ensembl_vep_{rs}.json").read_text())[0]
    tcs = [t for t in d.get("transcript_consequences", []) if t.get("gene_symbol") == "VWA1"]
    terms = sorted({c for t in tcs for c in t["consequence_terms"]})
    vep[rs] = dict(most_severe=d["most_severe_consequence"], vwa1_terms=terms,
                   vwa1_missense=any("missense" in c for c in terms))
out["vep"] = vep
out["any_vwa1_lead_missense"] = any(v["vwa1_missense"] for v in vep.values())
print(json.dumps(vep, indent=1))

# MXRA8 contrast summary
out["mxra8_contrast"] = [dict(instrument=r.instrument, dataset=r.dataset, b_pqtl=r.b_pqtl, b_pqtl_lead=r.b_pqtl_lead,
                              strong=bool(r.strong), z=r.z_diff, ibd_p=r.ibd_p) for r in ZM.itertuples()]
out["mxra8_top_ratio"] = {k: (None if v is None else dict(r=v[0], se=v[1])) for k, v in mtop.items()}
write_json(out, RES / "instruments.json")
print("02_instruments.py done")
