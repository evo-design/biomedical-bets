"""Step 3: allele look-ups and the CNDP1-mediated ratio test (light; runs on one core in seconds).

Exposure: plasma CNDP1 (Olink, UK Biobank Pharma Proteomics Project, GWAS Catalog GCST90468796).
Outcomes: urine carnosine, homocarnosine, and N-acetylcarnosine (German Chronic Kidney Disease study).
Instruments:
  trans  rs8102710-T and rs4932922-A at ZNF675 on chr19
  cis    lead variants of the UK Biobank Pharma Proteomics Project CNDP1 credible sets on chr18 (Open Targets 26.12)
         present in both files with effect-allele frequency 0.01-0.99
Statistic: Wald ratio R = beta_outcome / beta_CNDP1 (urine log2 units per plasma CNDP1 SD), SE = SE_outcome / |beta_CNDP1|.
Primary cis estimate: the strongest common (frequency 0.05-0.95), non-coding cis lead. Secondary: fixed-effect
inverse-variance-weighted (IVW) mean over all cis leads, with Cochran's Q.
Also: rs8102710-T on cerebrospinal fluid CNDP1 (Western et al. 2026) and the strongest CSF cis variant.

Writes results/allele_lookups.tsv, results/ratios.tsv, results/ratio_summary.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gzip  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from common import DL, GC, RES, RS4932922, RS8102710, lookup, norm_p, read_window, write_tsv  # noqa: E402

OUTCOMES = ["carnosine", "homocarnosine", "n_acetylcarnosine"]

# CNDP1 coding exons (MANE Select)
cds = []
with gzip.open(DL / "ncbi" / "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz", "rt") as f:
    for line in f:
        if 'gene_name "CNDP1"' in line:
            p = line.split("\t")
            if p[2] == "CDS":
                cds.append((int(p[3]), int(p[4])))
if not cds:
    raise SystemExit("no CNDP1 CDS rows in the MANE GTF")


def coding(variant):
    ch, pos, *_ = variant.split("_")
    return ch == "18" and any(a <= int(pos) <= b for a, b in cds)


W = {k: {w: read_window(acc, w) for w in ("cis", "trans")} for k, acc in GC.items()}

# ---------------------------------------------------------------- allele look-ups (trans alleles, all traits)
look = []
for tag, v in (("rs8102710-T", RS8102710), ("rs4932922-A", RS4932922)):
    for k in GC:
        r = lookup(W[k]["trans"], v)
        if r is None:
            raise SystemExit(f"{tag} missing from {k}")
        look.append(dict(allele=tag, variant=v, trait=k, accession=GC[k], **r, z=r["beta"] / r["se"]))
look = pd.DataFrame(look)

# CSF: the strongest cis variant for CNDP1 in the CSF study (assay check)
csf = W["cndp1_csf"]["cis"].copy()
top = csf.loc[csf.p_value.idxmin()]
csf_top = f"{top.chromosome}_{int(top.base_pair_location)}_{top.other_allele}_{top.effect_allele}"
r = lookup(csf, csf_top)
look = pd.concat([look, pd.DataFrame([dict(allele="CSF cis lead", variant=csf_top, trait="cndp1_csf",
                                           accession=GC["cndp1_csf"], **r, z=r["beta"] / r["se"])])], ignore_index=True)
write_tsv(look, RES / "allele_lookups.tsv")

# ---------------------------------------------------------------- Wald ratios
cs = pd.read_csv(RES / "ot_cndp1_credsets.tsv", sep="\t", dtype={"chromosome": str})
leads = cs[(cs.projectId == "UKB_PPP_EUR") & (cs.chromosome == "18")].sort_values("lead_pValueExponent")
leads = leads.leadVariantId.tolist()
print("UKB-PPP CNDP1 chr18 credible-set leads:", leads)

rows = []
for met in OUTCOMES:
    for tag, v, kind in [(x, x, "cis") for x in leads] + [("rs8102710-T", RS8102710, "trans"),
                                                         ("rs4932922-A", RS4932922, "trans")]:
        bx = lookup(W["cndp1_plasma"][kind], v)
        by = lookup(W[met][kind], v)
        if bx is None or by is None:
            rows.append(dict(set=kind, variant=v, label=tag, outcome=met,
                             note="missing in " + ("exposure" if bx is None else "outcome")))
            continue
        R, se = by["beta"] / bx["beta"], by["se"] / abs(bx["beta"])
        rows.append(dict(set=kind, variant=v, label=tag, rsid=bx["rsid"], outcome=met, coding=coding(v), eaf=bx["eaf"],
                         bx=bx["beta"], se_x=bx["se"], p_x=bx["p"], by=by["beta"], se_y=by["se"], p_y=by["p"],
                         z_y=by["beta"] / by["se"], R=R, se_R=se, lo=R - 1.96 * se, hi=R + 1.96 * se, p_R=norm_p(R / se),
                         note=""))
rat = pd.DataFrame(rows)
write_tsv(rat, RES / "ratios.tsv")

summ = []
for met in OUTCOMES:
    d = rat[(rat.set == "cis") & (rat.outcome == met) & rat.R.notna()]
    d = d[(d.eaf >= 0.01) & (d.eaf <= 0.99)]
    prim = d[(d.eaf >= 0.05) & (d.eaf <= 0.95) & (~d.coding.astype(bool))].sort_values("p_x").iloc[0]
    w = 1 / d.se_R ** 2
    ivw = float((d.R * w).sum() / w.sum())
    se_ivw = float(1 / np.sqrt(w.sum()))
    Q = float(((d.R - ivw) ** 2 * w).sum())
    dfq = len(d) - 1
    base = dict(outcome=met, n_cis=len(d), primary=prim.variant, primary_eaf=prim.eaf, primary_z_y=prim.z_y,
                R_cis=prim.R, se_cis=prim.se_R, lo_cis=prim.lo, hi_cis=prim.hi, p_cis=prim.p_R,
                R_ivw=ivw, se_ivw=se_ivw, lo_ivw=ivw - 1.96 * se_ivw, hi_ivw=ivw + 1.96 * se_ivw,
                Q=Q, Q_df=dfq, Q_p=float(chi2.sf(Q, dfq)),
                cis_min=float(d.R.min()), cis_max=float(d.R.max()))
    for tag in ("rs8102710-T", "rs4932922-A"):
        t = rat[(rat.set == "trans") & (rat.outcome == met) & (rat.label == tag)].iloc[0]
        key = "r1" if tag == "rs8102710-T" else "r2"
        base.update({f"R_{key}": t.R, f"se_{key}": t.se_R, f"lo_{key}": t.lo, f"hi_{key}": t.hi})
        for lab, r_, s_ in (("cis", prim.R, prim.se_R), ("ivw", ivw, se_ivw)):
            zdiff = abs(r_ - t.R) / np.sqrt(s_ ** 2 + t.se_R ** 2)
            base[f"{key}_in_{lab}_ci"] = bool(r_ - 1.96 * s_ <= t.R <= r_ + 1.96 * s_)
            base[f"{key}_over_{lab}"] = t.R / r_
            base[f"{key}_het_p_{lab}"] = norm_p(zdiff)
    # positive control: predicted z of the primary cis lead on the outcome if R_cis equalled R_trans (rs8102710)
    base["primary_pred_z"] = base["R_r1"] * prim.bx / prim.se_y
    summ.append(base)
summ = pd.DataFrame(summ)
write_tsv(summ, RES / "ratio_summary.tsv")
pd.set_option("display.width", 250)
print(rat[["outcome", "set", "label", "eaf", "bx", "by", "R", "se_R", "lo", "hi"]].to_string(index=False))
print(summ.T.to_string())
