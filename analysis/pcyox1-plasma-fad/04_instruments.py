"""Variant-by-variant comparison of plasma FAD (CLSA) with circulating PCYOX1 protein.

Instruments: every variant with a curated PCYOX1 protein association (P <= 5e-8) in Fenland plasma SomaScan, with the
second cis signal represented by rs72902450 (r2 0.98 with the Fenland marker rs12614299), plus the MHC signal that is
the second CLSA FAD locus. The one other Fenland variant, the rare rs188247550 near TM6SF2, has no row in the
mass-spectrometry file and is left out; instrument_summary.json records this, and numbers.json gives its FAD effect. PCYOX1 effects come from plasma mass
spectrometry (Niu et al. 2025), which measured every instrument, and, where curated, from Fenland SomaScan; CSF
SomaScan (Western et al. 2024) is listed as context. Ratios are FAD SD per PCYOX1 SD; the inverse-variance weighted
(IVW) slope through the origin uses the FAD standard errors only.
Writes results/instruments.tsv and results/instrument_summary.json.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import RES, ROWS, VARIANTS

INSTR = [("rs2706762", "PCYOX1 S149F", "cis, coding"), ("rs72902450", "PCYOX1 second signal", "cis, non-coding"),
         ("rs62395307", "MHC", "trans"), ("rs58542926", "TM6SF2 E167K", "trans"), ("rs668948", "APOB", "trans"),
         ("rs483082", "APOE", "trans"), ("rs174556", "FADS1-2", "trans")]

fad = pd.read_csv(RES / "clsa_instruments.tsv", sep="\t").set_index("rsid")
cat = pd.read_csv(RES / "catalog_pcyox1_fad.tsv", sep="\t", dtype=str)


def read_rows(path):
    d = pd.read_csv(path, sep="\t", dtype={"chromosome": str})
    return d


def aligned(d, rs):
    """Beta, SE and P of the allele named in common.VARIANTS, from harmonised rows."""
    c, p, a1, a2 = VARIANTS[rs]
    r = d[(d.chromosome == c) & (d.base_pair_location == p)]
    r = r[[{x, y} == {a1, a2} for x, y in zip(r.effect_allele, r.other_allele)]]
    if len(r) != 1:
        return np.nan, np.nan, np.nan
    r = r.iloc[0]
    s = 1 if r.effect_allele == a1 else -1
    return s * r.beta, r.standard_error, r.p_value


ms = read_rows(ROWS / "GCST90453398_plasma_ms_pcyox1.tsv")
csf = read_rows(ROWS / "GCST90426696_csf_somascan_pcyox1.tsv")


def fenland(rs):
    """Curated Fenland SomaScan effect of the named allele (catalog rows give |beta| and a direction word)."""
    snp = {"rs72902450": "rs12614299"}.get(rs, rs)
    r = cat[(cat["STUDY ACCESSION"] == "GCST90248900") & (cat.SNPS == snp)]
    if len(r) == 0:
        return np.nan
    r = r.iloc[0]
    b = float(r["OR or BETA"]) * (-1 if "decrease" in r["95% CI (TEXT)"] else 1)
    risk = r["STRONGEST SNP-RISK ALLELE"].split("-")[-1]
    named = VARIANTS[snp][2]
    return b if risk == named else -b   # rs12614299-C tags rs72902450-T (same direction in mass spectrometry)


rows = []
for rs, label, kind in INSTR:
    f = fad.loc[rs]
    mb, mse, mp = aligned(ms, rs)
    cb, cse, cp = aligned(csf, rs)
    rows.append(dict(rsid=rs, label=label, kind=kind, allele=VARIANTS[rs][2], fad_beta=f.beta, fad_se=f.se, fad_p=f.p,
                     ms_beta=mb, ms_se=mse, ms_p=mp, fenland_beta=fenland(rs), csf_beta=cb, csf_se=cse, csf_p=cp,
                     ratio_ms=f.beta / mb))
d = pd.DataFrame(rows)
d["ratio_fenland"] = d.fad_beta / d.fenland_beta
d.to_csv(RES / "instruments.tsv", sep="\t", index=False, float_format="%.6g")
print(d.to_string())

# IVW slope through the origin (FAD on PCYOX1, mass spectrometry), all instruments and trans instruments only;
# the reported slopes use second-order weights (ivw2), and the first-order fit is kept for comparison
def ivw(x, y, se):
    w = 1 / se ** 2
    b = np.sum(w * x * y) / np.sum(w * x ** 2)
    s = np.sqrt(1 / np.sum(w * x ** 2))
    resid = (y - b * x) / se
    q = float(np.sum(resid ** 2))
    return dict(slope=float(b), se=float(s), q=q, q_df=len(x) - 1, q_p=float(stats.chi2.sf(q, len(x) - 1)))


def ivw2(x, y, se_y, se_x, iters=100, tol=1e-12):
    """Second-order weights: var = se_y^2 + slope^2 se_x^2, which counts the error in the PCYOX1 effects (the
    mass-spectrometry study is about a third the size of CLSA); iterated to a fixed point from the first-order slope."""
    b = ivw(x, y, se_y)["slope"]
    for _ in range(iters):
        v = se_y ** 2 + b ** 2 * se_x ** 2
        nb = np.sum(x * y / v) / np.sum(x ** 2 / v)
        done = abs(nb - b) < tol
        b = nb
        if done:
            break
    v = se_y ** 2 + b ** 2 * se_x ** 2
    q = float(np.sum((y - b * x) ** 2 / v))
    return dict(slope=float(b), se=float(np.sqrt(1 / np.sum(x ** 2 / v))), q=q, q_df=len(x) - 1,
                q_p=float(stats.chi2.sf(q, len(x) - 1)))


tr = d[d.kind == "trans"]
summ = {"all": ivw2(d.ms_beta.values, d.fad_beta.values, d.fad_se.values, d.ms_se.values),
        "trans": ivw2(tr.ms_beta.values, tr.fad_beta.values, tr.fad_se.values, tr.ms_se.values),
        "all_first_order": ivw(d.ms_beta.values, d.fad_beta.values, d.fad_se.values),
        "ms_f": {rs: float((b / s) ** 2) for rs, b, s in zip(d.rsid, d.ms_beta, d.ms_se)},
        "same_sign": int(np.sum(np.sign(d.ms_beta) == np.sign(d.fad_beta))), "n": len(d)}
# expected CLSA z at TM6SF2 E167K from the cis-missense ratio (Fenland), and observed
r_cis = float(d.set_index("rsid").loc["rs2706762", "fad_beta"] / d.set_index("rsid").loc["rs2706762", "fenland_beta"])
t = d.set_index("rsid").loc["rs58542926"]
summ["tm6sf2"] = {"expected_fad_beta": r_cis * float(t.fenland_beta), "expected_z": r_cis * float(t.fenland_beta) / float(t.fad_se),
                  "observed_z": float(t.fad_beta / t.fad_se), "ratio_cis_fenland": r_cis}
# Fenland variants not used as instruments, and whether the mass-spectrometry file has them
used = {rs for rs, _, _ in INSTR} | {"rs12614299"}
left = sorted(set(cat.loc[cat["STUDY ACCESSION"] == "GCST90248900", "SNPS"]) - used)
summ["fenland_left_out"] = {rs: {"in_ms": bool(not np.isnan(aligned(ms, rs)[0]))} for rs in left}
print(json.dumps(summ, indent=1))
json.dump(summ, open(RES / "instrument_summary.json", "w"), indent=1, sort_keys=True)
