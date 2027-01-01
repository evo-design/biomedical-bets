"""Step 3: what the ADH1A splice allele does to gluconate and to related sugars, sugar acids, and sugar alcohols.

Reads the cached GWAS Catalog rows (DL/gwascat_rows) for every study in results/studies.tsv and extracts
rs28364331 (oriented to G), rs138883026 (oriented to A), and ADH1B rs1229984 (oriented to T, the His48 allele).
z = beta / SE (or, when a file gives no SE, the signed normal quantile of P). Rows of rs28364331 whose effect-allele
frequency lies outside 0.5-3.5% are dropped as mismatched.

Effect units: CLSA (standardized log levels), METSIM, and the Jackson Heart Study (inverse-normalized residuals) report
effects in SD units. GCKD (log2 residuals), Knight ADRC (log10 of median-normalized levels), and the Wang et al. brain
and spinal-fluid studies (log10) report effects on a log scale, so for those cohorts beta_sd = z / sqrt(2 N f (1 - f))
and se_sd = 1 / sqrt(2 N f (1 - f)), with f the effect-allele frequency of the row (residual-SD units).

Meta-analysis: Stouffer's method with sqrt(N) weights, over the independent blood cohorts (CLSA, GCKD plasma,
Knight ADRC European ancestry, Shin 2014, Rhee 2022 European ancestry) and, for the blood-plus-urine version, GCKD
urine as well. GCKD plasma and urine come from the same participants and their null correlation is not reported, so
the blood-plus-urine denominator treats the two as fully correlated (RHO_GCKD = 1, a conservative bound). Shin 2014 is
listed but contributes no rows: rs28364331 is absent from all of its files (status variant_absent in
profile_rows.tsv), so the combined z covers CLSA, GCKD, Knight, and Rhee 2022 (CRIC). Two outcomes are distinguished:
  alditol route   a sugar alcohol (sorbitol, mannitol, arabitol, xylitol, ribitol, erythritol, threitol) rises,
                  at meta z >= +3 or at z >= +1.96 in at least two cohorts (GCKD plasma and urine counted as one
                  cohort), with none at meta z <= -3;
  aldose route    no alditol moves (|meta z| < 3), at least two aldonates fall to meta z <= -3, and no matching
                  aldose falls to meta z <= -3.
Correlated-precursor check: within each cohort, every measured metabolite outside the gluconate family at P < 1e-4,
with its |beta| as a fraction of the gluconate |beta| (precursor_check.tsv also lists the largest |beta| per cohort at
any P).

Outputs (results/): profile_rows.tsv (every extracted row), profile_meta.tsv (blood and blood-plus-urine meta z per
metabolite), gluconate_cohorts.tsv (gluconate rows with expected z, left empty where the cohort gives no allele frequency),
profile_summary.json.
"""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy.stats import norm  # noqa: E402
from common import DL, RES, VARIANTS, write_tsv  # noqa: E402

BLOOD = ["CLSA", "GCKD_plasma", "Yang_EUR", "Shin2014", "Rhee_EUR"]
LOG_SCALE = {"GCKD_plasma", "GCKD_urine", "Yang_EUR", "Wang_brain", "Wang_CSF"}   # effects on a log scale (sources' methods)
PAIRED = ("GCKD_plasma", "GCKD_urine")   # same participants
RHO_GCKD = 1.0                           # assumed null correlation of the paired GCKD z values (upper bound)
KEYMAP = {"mannitol/sorbitol": "mannitol/sorbitol", "sorbitol": "mannitol/sorbitol", "mannitol": "mannitol/sorbitol",
          "arabitol/xylitol": "arabitol/xylitol", "galactonic acid": "galactonate", "threonic acid": "threonate",
          "ribonic acid": "ribonate", "gluconic acid": "gluconate"}
ALDITOLS = {"mannitol/sorbitol", "arabitol/xylitol", "ribitol", "erythritol", "threitol", "arabitol", "xylitol"}
ALDONATES = ["gulonate", "mannonate", "arabonate/xylonate", "ribonate", "lyxonate", "galactonate", "threonate",
             "erythronate"]
ALDOSES = ["mannose", "xylose", "arabinose", "ribose", "glucose", "fructose/glucose/galactose"]
MATCH = {"mannonate": ["mannose"], "arabonate/xylonate": ["xylose", "arabinose"], "ribonate": ["ribose"],
         "galactonate": ["fructose/glucose/galactose"]}
GLUC_FAMILY = {"gluconate", "gluconolactone", "2-ketogluconic acid", "2-keto-3-deoxy-gluconate"}


def fl(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def parse(f):
    lines = f.read_text().splitlines()
    hdr = lines[0].split("\t")
    out = {}
    for ln in lines[1:]:
        x = dict(zip(hdr, ln.split("\t")))
        try:
            pos = int(x.get("base_pair_location", x.get("hm_pos", "0")))
        except ValueError:
            continue
        if str(x.get("chromosome", x.get("hm_chrom", ""))) != "4":
            continue
        for k, (_, _, p, ta, oa) in VARIANTS.items():
            e, o = x.get("effect_allele"), x.get("other_allele")
            if pos != p or {e, o} != {ta, oa}:
                continue
            sgn = 1 if e == ta else -1
            b, se, pv, eaf = fl(x.get("beta")), fl(x.get("standard_error")), fl(x.get("p_value")), \
                fl(x.get("effect_allele_frequency"))
            if eaf in (0.0, 1.0):   # one study rounds frequencies to one decimal; 0 or 1 carries no information
                eaf = float("nan")
            if not math.isnan(se) and se > 0:
                z = b / se
            elif not math.isnan(pv) and pv > 0:
                z = math.copysign(norm.isf(pv / 2), b)
            else:
                z = float("nan")
            out[k] = dict(beta=sgn * b, se=se, p=pv, z=sgn * z,
                          eaf=float("nan") if math.isnan(eaf) else (eaf if sgn == 1 else 1 - eaf))
    return out


def stouffer(xs):
    """Weighted Stouffer z (weights sqrt(N)); the paired GCKD plasma and urine rows enter with correlation RHO_GCKD."""
    w = {x["cohort"]: math.sqrt(x["n"]) for x in xs}
    if len(w) != len(xs):
        raise RuntimeError(f"duplicate cohort in Stouffer input: {[x['cohort'] for x in xs]}")
    var = sum(wi * wi for wi in w.values())
    if all(c in w for c in PAIRED):
        var += 2 * RHO_GCKD * w[PAIRED[0]] * w[PAIRED[1]]
    return sum(w[x["cohort"]] * x["z"] for x in xs) / math.sqrt(var)


def sd_scale(row):
    """Per-allele effect and SE in SD units (converted from z for cohorts that report log-scale effects)."""
    z, n, f = row["z"], row["n"], row["eaf"]
    if row["cohort"] in LOG_SCALE:
        if math.isnan(z) or math.isnan(f):
            return float("nan"), float("nan")
        s = math.sqrt(2 * n * f * (1 - f))
        return z / s, 1 / s
    se = row["se"] if not math.isnan(row["se"]) and row["se"] > 0 else abs(row["beta"]) / abs(z)
    return row["beta"], se


def main():
    studies = pd.read_csv(RES / "studies.tsv", sep="\t")
    rows = []
    for r in studies.itertuples(index=False):
        f = DL / "gwascat_rows" / f"{r.acc}.tsv"
        coh = r.cohort + ("_" + r.fluid if r.cohort == "GCKD" else "")
        base = dict(acc=r.acc, cohort=coh, fluid=r.fluid, cls=r.cls, metabolite=r.metabolite,
                    key=KEYMAP.get(r.metabolite, r.metabolite), n=int(r.n))
        if not f.exists():
            rows.append(dict(base, status="not_read"))
            continue
        got = parse(f)
        for k in VARIANTS:
            if k in got:
                rows.append(dict(base, status="ok", variant=k, **got[k]))
            elif k == "A":
                rows.append(dict(base, status="variant_absent", variant=k))
    df = pd.DataFrame(rows)
    df = df.sort_values(["variant", "cohort", "cls", "key", "acc"], na_position="last").reset_index(drop=True)
    sd = [sd_scale(x) if x["status"] == "ok" else (float("nan"), float("nan")) for x in df.to_dict("records")]
    df["beta_sd"] = [a for a, _ in sd]
    df["se_sd"] = [b for _, b in sd]
    write_tsv(df, RES / "profile_rows.tsv")

    ok = df[df["status"] == "ok"].copy()
    bad = ok[(ok["variant"] == "A") & ok["eaf"].notna() & ((ok["eaf"] < 0.005) | (ok["eaf"] > 0.035))]
    if len(bad):
        print("WARN dropped rs28364331 rows with mismatched frequency:", bad[["acc", "eaf"]].values.tolist())
    ok = ok.drop(bad.index)
    A = ok[ok["variant"] == "A"]
    recs = A.to_dict("records")

    meta = []
    for key in sorted(A["key"].unique()):
        xb = [x for x in recs if x["key"] == key and x["cohort"] in BLOOD and not math.isnan(x["z"])]
        xu = [x for x in recs if x["key"] == key and x["cohort"] in BLOOD + ["GCKD_urine"] and not math.isnan(x["z"])]
        if not xu:
            continue
        cls = (xb or xu)[0]["cls"]
        meta.append(dict(key=key, cls=cls,
                         blood_z=stouffer(xb) if xb else float("nan"), blood_k=len(xb),
                         blood_urine_z=stouffer(xu), blood_urine_k=len(xu),
                         per_cohort=",".join(f"{x['cohort']}:{x['z']:+.2f}" for x in sorted(xu, key=lambda x: x["cohort"]))))
    meta = pd.DataFrame(meta).sort_values(["cls", "key"]).reset_index(drop=True)
    write_tsv(meta, RES / "profile_meta.tsv")
    m = meta.set_index("key")

    # outcomes
    alds = [k for k in m.index if k in ALDITOLS]
    ald_up = [k for k in alds if m.loc[k, "blood_z"] >= 3]
    ald_dn = [k for k in alds if m.loc[k, "blood_z"] <= -3]
    two = [k for k in ALDITOLS
           if len({x["cohort"].split("_")[0] if x["cohort"] in PAIRED else x["cohort"]
                   for x in recs if x["key"] == k and x["z"] >= 1.96
                   and x["cohort"] in BLOOD + ["GCKD_urine"]}) >= 2]
    alditol_route = (bool(ald_up) or bool(two)) and not ald_dn
    falling = [k for k in ALDONATES if k in m.index and m.loc[k, "blood_urine_z"] <= -3]
    match_fall = [a for k in falling for a in MATCH.get(k, []) if a in m.index and m.loc[a, "blood_urine_z"] <= -3]
    aldose_route = (not ald_up and not ald_dn and all(abs(m.loc[k, "blood_z"]) < 3 for k in alds)
                    and len(falling) >= 2 and not match_fall)

    # correlated precursor: largest non-gluconate-family |beta| relative to gluconate, per cohort
    prec, sig_rows = [], []
    for coh in sorted(A["cohort"].unique()):
        g = A[(A["cohort"] == coh) & (A["key"] == "gluconate")]
        o = A[(A["cohort"] == coh) & (~A["key"].isin(GLUC_FAMILY))]
        if g.empty or o.empty:
            continue
        gb = abs(float(g["beta"].iloc[0]))
        top = o.loc[o["beta"].abs().idxmax()]
        prec.append(dict(cohort=coh, gluconate_beta=float(g["beta"].iloc[0]), top=top["metabolite"],
                         top_beta=float(top["beta"]), ratio=abs(top["beta"]) / gb, top_p=float(top["p"])))
        # every metabolite at P < 1e-4, not only the one with the largest |beta|
        for x in o[o["p"] < 1e-4].itertuples():
            sig_rows.append(dict(cohort=coh, top=x.metabolite, ratio=abs(x.beta) / gb, top_p=float(x.p)))
    prec = pd.DataFrame(prec)
    sig = pd.DataFrame(sig_rows, columns=["cohort", "top", "ratio", "top_p"])

    # gluconate rows by cohort, with the z expected if each cohort had the CLSA effect size
    g = A[A["key"] == "gluconate"].copy()
    c_ref = g[g["cohort"] == "CLSA"]   # CLSA gluconate row, read from the parsed rows
    if len(c_ref) != 1:
        raise RuntimeError(f"expected one CLSA gluconate row for rs28364331, found {len(c_ref)}")
    c_ref = c_ref.iloc[0]
    ref_f = float(c_ref["eaf"])
    ref = abs(float(c_ref["z"])) / math.sqrt(int(c_ref["n"]) * ref_f * (1 - ref_f))
    g["z_expected"] = [ref * math.sqrt(n * f * (1 - f)) for n, f in zip(g["n"], g["eaf"])]   # NaN without a cohort EAF
    g["obs_over_exp"] = g["z"].abs() / g["z_expected"]
    # GCKD gives the frequency to two decimals (0.02): ratio at the ends of the rounding interval [0.015, 0.025]
    for lab, f in (("lo_f", 0.025), ("hi_f", 0.015)):
        g[f"obs_over_exp_{lab}"] = [abs(z) / (ref * math.sqrt(n * f * (1 - f))) if c in PAIRED else float("nan")
                                    for z, n, c in zip(g["z"], g["n"], g["cohort"])]
    g["se_used"] = g["se"].where(g["se"].notna() & (g["se"] > 0), g["beta"].abs() / g["z"].abs())
    write_tsv(g.sort_values(["cohort", "acc"]).reset_index(drop=True), RES / "gluconate_cohorts.tsv")

    # ADH1B His48 control over every row read
    b1 = ok[ok["variant"] == "ADH1B"]
    b1g = b1[b1["key"] == "gluconate"]
    clsa = A[A["cohort"] == "CLSA"].set_index("key")
    summ = dict(
        studies=int(len(studies)),
        studies_read=int((df.drop_duplicates("acc")["status"] != "not_read").sum()),
        a_rows=int(len(A)), a_absent=int((df["status"] == "variant_absent").sum()),
        a_absent_by_cohort={k: int(v) for k, v in df[df["status"] == "variant_absent"].groupby("cohort").size().items()},
        alditol_route=bool(alditol_route), aldose_route=bool(aldose_route), aldonates_falling=falling,
        n_aldonates_tested=int(sum(k in m.index for k in ALDONATES)),
        alditol_max_abs_blood_z=float(max(abs(m.loc[k, "blood_z"]) for k in alds)),
        precursor_max_ratio_sig=float(sig["ratio"].max()) if len(sig) else float("nan"),
        precursor_max_ratio_sig_cohort=str(sig.loc[sig["ratio"].idxmax(), "cohort"]) if len(sig) else "",
        precursor_max_ratio_sig_metabolite=str(sig.loc[sig["ratio"].idxmax(), "top"]) if len(sig) else "",
        adh1b_rows=int(len(b1)), adh1b_max_abs_z=float(b1["z"].abs().max()),
        adh1b_gluconate={r.cohort: float(r.z) for r in b1g.itertuples()},
        clsa_ci={k: [float(clsa.loc[k, "beta"]), float(clsa.loc[k, "beta"] - 1.96 * clsa.loc[k, "se"]),
                     float(clsa.loc[k, "beta"] + 1.96 * clsa.loc[k, "se"])]
                 for k in ["gluconate", "mannitol/sorbitol", "arabitol/xylitol", "ribitol", "erythritol"]
                 if k in clsa.index},
        clsa_expected_z_0p2sd={k: float(0.2 * math.sqrt(2 * clsa.loc[k, "eaf"] * (1 - clsa.loc[k, "eaf"]) * clsa.loc[k, "n"]))
                               for k in ["mannitol/sorbitol", "arabitol/xylitol", "ribitol", "erythritol"]
                               if k in clsa.index},
    )
    with open(RES / "profile_summary.json", "w") as fo:
        json.dump(summ, fo, indent=1, sort_keys=True)
    write_tsv(prec, RES / "precursor_check.tsv")
    print(meta.to_string())
    print(json.dumps(summ, indent=1, sort_keys=True))
    print(g[["cohort", "acc", "beta", "se", "z", "p", "eaf", "n", "z_expected", "obs_over_exp"]].to_string())


if __name__ == "__main__":
    main()
