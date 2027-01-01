#!/usr/bin/env python3
"""Gene-burden results and carrier odds ratios for TMPRSS6 in UK Biobank exomes (Genebass).

Inputs: DL/genebass/ (00_fetch_api.py). Outputs (results/):
  burden_by_phenotype.tsv   Genebass SAIGE-GENE burden p and beta for each anaemia phenotype and variant set
  carrier_or.tsv            crude carrier odds ratio per phenotype and variant set, from per-variant allele
                            frequencies in cases and controls (carrier = one allele; no homozygous pLoF carriers)
  same_carriers.tsv         variant records that occur in the same people (identical allele counts and identical
                            per-variant results for all eight phenotypes with per-variant results); each such group
                            is one allele and is counted once, by its first record, in every count and estimate below
  plof_variants_d50.tsv     each pLoF variant: allele count, carriers among D50 cases and controls, expected cases
  leave_one_out_d50.tsv     pLoF carrier odds ratio for D50 with each variant left out in turn
  red_cell.tsv              six red-cell indices, pLoF and synonymous sets: Genebass burden p and beta, and the
                            per-allele effect in inverse-normal (SD) units, the inverse-variance-weighted mean of the
                            per-variant SAIGE betas (SE of each from its beta and two-sided p)
  anaemia_panel.tsv         signed burden z (sign of beta times the normal quantile of p) for the anaemia phenotypes in
                            common.PANEL, pLoF and synonymous
  phewas_plof.tsv           pLoF burden result for every phenotype, with description, ranked by p
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm

from common import DL, RES, ANAEMIAS, MASKS, RED_CELL, D50, PANEL

RES.mkdir(parents=True, exist_ok=True)
G = DL / "genebass"
phen = pd.DataFrame(json.loads((G / "phenotypes.json").read_text()))
phen = phen.set_index("analysis_id")
qc = pd.DataFrame(json.loads((G / "variant_qc.json").read_text())).set_index("variant_id")


def crude_or(a, b, c, d):
    """Sample odds ratio, Wald 95% CI (Haldane +0.5 only if a cell is zero), and Fisher exact two-sided p."""
    p = fisher_exact([[a, b], [c, d]])[1]
    aa, bb, cc, dd = (x + 0.5 for x in (a, b, c, d)) if min(a, b, c, d) == 0 else (a, b, c, d)
    orr = (aa * dd) / (bb * cc)
    se = np.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    return orr, np.exp(np.log(orr) - 1.96 * se), np.exp(np.log(orr) + 1.96 * se), p, bool(min(a, b, c, d) == 0)


# ---------------------------------------------------------------- records carried by the same people
# Genebass can list a complex indel as several adjacent records. Records whose allele counts and per-variant SAIGE
# results (beta and P) are identical for every phenotype with per-variant results (D50, D64, and six red-cell indices)
# are carried by the same people, so each such group counts as one allele.
TRAITS = [aid for aid, _ in ANAEMIAS] + [f"continuous-{code}-both_sexes--irnt" for code, _ in RED_CELL]
PV = {t: pd.DataFrame(json.loads((G / f"variants_{t}.json").read_text())).set_index("variant_id") for t in TRAITS}
groups = {}
for vid in sorted(set().union(*(set(d.index) for d in PV.values()))):
    vals = [PV[t].loc[vid, c] if vid in PV[t].index else np.nan for t in TRAITS for c in ("BETA", "Pvalue")]
    if vid not in qc.index or any(pd.isna(x) for x in vals):
        continue
    groups.setdefault((int(qc.loc[vid, "allele_count"]), tuple(float(x) for x in vals)), []).append(vid)


def pos(vid):
    return int(vid.split("-")[1])


same = []
for g in groups.values():
    if len(g) > 1:
        g = sorted(g, key=pos)
        same += [dict(group=g[0], variant_id=v, allele_count=int(qc.loc[v, "allele_count"]), kept=v == g[0],
                      consequence=qc.loc[v, "consequence"]) for v in g]
same = pd.DataFrame(same, columns=["group", "variant_id", "allele_count", "kept", "consequence"])
same.to_csv(RES / "same_carriers.tsv", sep="\t", index=False)
DROP = set(same.loc[~same.kept, "variant_id"])
print(f"{len(DROP)} variant records carried by the same people as another record; counted once", flush=True)

burden_rows, or_rows = [], []
for aid, label in ANAEMIAS:
    an = json.loads((G / f"analysis_{aid}.json").read_text())
    va = pd.DataFrame(json.loads((G / f"variants_{aid}.json").read_text())).set_index("variant_id")
    n1, n0 = int(phen.loc[aid, "n_cases"]), int(phen.loc[aid, "n_controls"])
    for x in an:
        m = x["annotation"]
        if m not in MASKS:
            continue
        ids = [i for i in x["marker_ids"] if i not in DROP]
        missing = [i for i in ids if i not in va.index]
        if missing:
            raise RuntimeError(f"{aid} {m}: {len(missing)} marker ids lack per-variant rows, e.g. {missing[:3]}")
        v = va.loc[ids]
        a = int((v["AF.Cases"] * 2 * n1).round().sum())
        c = int((v["AF.Controls"] * 2 * n0).round().sum())
        orr, lo, hi, p, haldane = crude_or(a, n1 - a, c, n0 - c)
        burden_rows.append(dict(analysis_id=aid, phenotype=label, mask=m, n_cases=n1, n_controls=n0,
                                total_variants=int(x["total_variants"]), n_alleles=len(ids),
                                p_burden=float(x["Pvalue_Burden"]),
                                beta_burden=float(x["BETA_Burden"]), p_skato=float(x["Pvalue"])))
        or_rows.append(dict(analysis_id=aid, phenotype=label, mask=m, n_cases=n1, n_controls=n0,
                            carriers_cases=a, carriers_controls=c, carrier_case_rate=a / (a + c),
                            overall_case_rate=n1 / (n1 + n0), crude_or=orr, or_lo=lo, or_hi=hi, fisher_p=p,
                            haldane=haldane))
        if aid == D50 and m == "pLoF":
            hom = qc.reindex(ids)["homozygote_count"]
            if hom.isna().any():
                raise RuntimeError("pLoF variants missing from the variant QC records")
            if hom.sum() != 0:
                raise RuntimeError(f"{int(hom.sum())} homozygous pLoF carriers: the one-allele-per-carrier rule fails")
            tot = n1 + n0
            pv = v.assign(carriers_cases=(v["AF.Cases"] * 2 * n1).round().astype(int),
                          carriers_controls=(v["AF.Controls"] * 2 * n0).round().astype(int))
            pv["carriers"] = pv.carriers_cases + pv.carriers_controls
            pv["expected_cases"] = pv.carriers * n1 / tot
            q = qc.loc[ids]
            pv["consequence"] = q["consequence"]
            pv["hgvsp"] = q["hgvsp"].fillna("").str.replace(r"^ENSP\d+\.\d+:", "", regex=True)
            pv["hgvsc"] = q["hgvsc"].fillna("").str.replace(r"^ENST\d+\.\d+:", "", regex=True)
            pv = pv.reset_index().sort_values(["carriers", "variant_id"], ascending=[False, True])
            pv[["variant_id", "consequence", "hgvsc", "hgvsp", "carriers", "carriers_cases", "carriers_controls",
                "expected_cases", "BETA", "Pvalue"]].to_csv(RES / "plof_variants_d50.tsv", sep="\t", index=False)
            loo = []
            for vid in pv.variant_id:
                r = pv[pv.variant_id != vid]
                a2, c2 = int(r.carriers_cases.sum()), int(r.carriers_controls.sum())
                o2, l2, h2, p2, _ = crude_or(a2, n1 - a2, c2, n0 - c2)
                loo.append(dict(left_out=vid, carriers_left_out=int(pv.loc[pv.variant_id == vid, "carriers"].iloc[0]),
                                carriers_cases=a2, carriers_controls=c2, crude_or=o2, or_lo=l2, or_hi=h2, fisher_p=p2))
            pd.DataFrame(loo).to_csv(RES / "leave_one_out_d50.tsv", sep="\t", index=False)

pd.DataFrame(burden_rows).to_csv(RES / "burden_by_phenotype.tsv", sep="\t", index=False)
pd.DataFrame(or_rows).to_csv(RES / "carrier_or.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- PheWAS and red-cell indices
masks_d50 = {x["annotation"]: [i for i in x["marker_ids"] if i not in DROP]
             for x in json.loads((G / f"analysis_{D50}.json").read_text())}
key = ["trait_type", "phenocode", "pheno_sex", "coding", "modifier"]
ph = phen.reset_index()[key + ["analysis_id", "description", "coding_description", "n_cases", "n_controls"]]
red, panel = [], []
for bs in ("pLoF", "synonymous"):
    pw = pd.DataFrame(json.loads((G / f"phewas_{bs}.json").read_text())["phewas"])
    pw = pw.merge(ph, on=key, how="left", validate="one_to_one")
    if pw.analysis_id.isna().any():
        raise RuntimeError(f"{int(pw.analysis_id.isna().sum())} PheWAS rows without a phenotype record ({bs})")
    pw["binary"] = pw.trait_type != "continuous"
    if bs == "pLoF":
        out = pw[["analysis_id", "trait_type", "description", "coding_description", "n_cases", "binary",
                  "Pvalue_Burden", "BETA_Burden", "total_variants"]].sort_values(["Pvalue_Burden", "analysis_id"])
        out.to_csv(RES / "phewas_plof.tsv", sep="\t", index=False)
    for code, lab in RED_CELL:
        aid = f"continuous-{code}-both_sexes--irnt"
        r = pw[pw.analysis_id == aid]
        if len(r) != 1:
            raise RuntimeError(f"expected one PheWAS row for {aid} ({bs}), got {len(r)}")
        r = r.iloc[0]
        va = pd.DataFrame(json.loads((G / f"variants_{aid}.json").read_text())).set_index("variant_id")
        ids = masks_d50[bs]
        v = va.reindex(ids)
        nmiss = int(v.BETA.isna().sum())
        if nmiss and bs == "pLoF":
            raise RuntimeError(f"{aid} {bs}: {nmiss} pLoF variants without per-variant results")
        if nmiss:  # the per-trait variant QC differs slightly from the D50 analysis; log and use the rest
            print(f"WARNING {aid} {bs}: {nmiss} of {len(ids)} variants have no per-variant result; left out of the IVW",
                  flush=True)
            v = v.dropna(subset=["BETA"])
        se_v = np.abs(v.BETA) / norm.isf(v.Pvalue / 2)
        if not (np.isfinite(se_v) & (se_v > 0)).all():
            raise RuntimeError(f"{aid} {bs}: per-variant SE could not be derived for every variant")
        w = 1 / se_v ** 2
        b_ivw = float((w * v.BETA).sum() / w.sum())
        se_ivw = float(np.sqrt(1 / w.sum()))
        red.append(dict(mask=bs, phenocode=code, trait=lab, n=int(r.n_cases), total_variants=int(r.total_variants),
                        p_burden=float(r.Pvalue_Burden), beta_burden=float(r.BETA_Burden),
                        z_burden=float(np.sign(r.BETA_Burden) * norm.isf(r.Pvalue_Burden / 2)),
                        n_variants_ivw=int(len(v)), beta_ivw=b_ivw, se_ivw=se_ivw, lo_ivw=b_ivw - 1.96 * se_ivw,
                        hi_ivw=b_ivw + 1.96 * se_ivw, p_ivw=float(2 * norm.sf(abs(b_ivw / se_ivw)))))
    for aid, lab in PANEL:
        r = pw[pw.analysis_id == aid]
        if len(r) != 1:
            raise RuntimeError(f"expected one PheWAS row for {aid} ({bs}), got {len(r)}")
        r = r.iloc[0]
        p, b = float(r.Pvalue_Burden), float(r.BETA_Burden)
        panel.append(dict(mask=bs, analysis_id=aid, phenotype=lab, n_cases=int(r.n_cases), beta=b, p=p,
                          z=np.sign(b) * norm.isf(p / 2)))
pd.DataFrame(red).to_csv(RES / "red_cell.tsv", sep="\t", index=False)
pd.DataFrame(panel).to_csv(RES / "anaemia_panel.tsv", sep="\t", index=False)
print(pd.DataFrame(or_rows)[["phenotype", "mask", "carriers_cases", "carriers_controls", "crude_or", "or_lo", "or_hi",
                             "fisher_p"]].to_string())
print("01_carriers.py: done", flush=True)
