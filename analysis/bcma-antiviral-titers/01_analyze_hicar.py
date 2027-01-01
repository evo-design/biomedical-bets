"""Re-analyze individual-patient longitudinal pathogen-specific antibody titers from the HICAR cohort
(Ozog et al. 2026, Nature Communications, Source Data MOESM4).

Uses sheet Fig3a_l (all observations) to verify exact calibration of the 11 scalar seroprotection cutoffs
from Supplementary Table 19 against the published cross-sectional counts in sheet FigS7a_l (66 cells).
Runs the primary longitudinal loss analysis on sheet FigS11a_l (observations without intervening
pathogen-specific vaccination) across the 11 pathogens (8 viral: Hepatitis A, Hepatitis B, VZV, Measles,
Mumps, Rubella, Polio 1, Polio 3; 3 bacterial: HiB, Tetanus, Diphtheria; S. pneumoniae seroprotection was defined by
antibody-level categories (above "modest", Supplementary Fig. 7) rather than a single cutoff, so it is excluded).
Also reports a sensitivity comparison on Fig3a_l,
patient-level heterogeneity, per-pathogen loss, baseline-to-cutoff headroom stratification, and IVIG
adversarial sensitivity bounds.

Writes deterministic summary tables under analysis/bcma-antiviral-titers/results/.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.proportion import proportion_confint

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "bcma-antiviral-titers"
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)
XL = DATA / SLUG / "41467_2026_71473_MOESM4_ESM.xlsx"

# Published seroprotection thresholds (Ozog et al. 2026, Supplementary Table 19).
# HiB is strictly greater than 1.00 mg/L; the other 10 are >= threshold.
THRESHOLDS = {
    "Hepatitis A": (1.0, False, "viral"),
    "Hepatitis B": (12.0, False, "viral"),
    "VZV": (165.0, False, "viral"),
    "Measles": (16.5, False, "viral"),
    "Mumps": (11.0, False, "viral"),
    "Rubella": (1.0, False, "viral"),
    "Polio 1": (8.0, False, "viral"),
    "Polio 3": (8.0, False, "viral"),
    "HiB": (1.0, True, "bacterial"),
    "Tetanus": (0.01, False, "bacterial"),
    "Diphtheria": (0.01, False, "bacterial"),
}

S7_NAME = {
    "Hepatitis A": "Hepatitis A Virus",
    "Hepatitis B": "Hepatitis B Virus",
    "Polio 1": "Poliovirus Type 1",
    "Polio 3": "Poliovirus Type 3",
    "VZV": "Varicella Zoster Virus",
    "Measles": "Measles",
    "Mumps": "Mumps",
    "Rubella": "Rubella",
    "HiB": "Haemophilus influenzae type B",
    "Tetanus": "C. tetani",
    "Diphtheria": "C. diphtheriae",
}

VIRAL = sorted(k for k, v in THRESHOLDS.items() if v[2] == "viral")


def norm_tp(val):
    s = str(val).strip()
    if s.startswith("Pre"):
        return "pre"
    if s.startswith("6mo"):
        return "6mo"
    if s.startswith("1yr"):
        return "1yr"
    raise ValueError(f"unexpected timepoint: {s}")


def is_protected(pathogen, raw):
    thr, strict, _ = THRESHOLDS[pathogen]
    if strict:
        return raw > thr * (1.0 + 1e-6)
    return raw >= thr * (1.0 - 1e-6)


def prep_sheet(sheet_name):
    df = pd.read_excel(XL, sheet_name=sheet_name)
    df = df[["pathogen3", "target", "id", "timepoint", "ant_log10_value"]].copy()
    df = df[df["pathogen3"].isin(THRESHOLDS)].copy()
    df["raw"] = 10.0 ** df["ant_log10_value"].astype(float) - 1.0
    # Most tests record values below detection at half the detection limit, but diphtheria and hepatitis B values
    # below detection appear in the workbook as exactly 0. For fold changes ("val"), a zero takes half of the
    # pathogen's smallest non-zero value in the sheet, the convention HICAR used for zero baselines in its own
    # fold-change calculations. Protection status always uses the recorded value ("raw").
    nz_min = df[df["raw"] > 0].groupby("pathogen3")["raw"].min()
    df["val"] = df["raw"].where(df["raw"] > 0, df["pathogen3"].map(nz_min) / 2.0)
    if df["val"].isna().any() or (df["val"] <= 0).any():
        raise RuntimeError(f"{sheet_name}: zero values without a non-zero value for the same pathogen")
    df["threshold"] = df["pathogen3"].map(lambda p: THRESHOLDS[p][0])
    df["kind"] = df["pathogen3"].map(lambda p: THRESHOLDS[p][2])
    df["prot"] = [is_protected(p, r) for p, r in zip(df["pathogen3"], df["raw"])]
    df["tp"] = df["timepoint"].map(norm_tp)
    return df


def cluster_boot_ci(sub, seed=42, n_boot=10000):
    """Patient-cluster percentile bootstrap 95% CI for pair-level loss proportion."""
    rng = np.random.default_rng(seed)
    by_pt = sub.groupby("id")["lost"].agg(["sum", "count"]).sort_index()
    sums = by_pt["sum"].to_numpy(dtype=float)
    cnts = by_pt["count"].to_numpy(dtype=float)
    m = len(sums)
    idx = rng.integers(0, m, size=(n_boot, m))
    props = sums[idx].sum(axis=1) / cnts[idx].sum(axis=1)
    lo, hi = np.percentile(props, [2.5, 97.5])
    return float(lo), float(hi)


def build_pairs(df):
    pre = df[df["tp"] == "pre"].set_index(["target", "id", "pathogen3"])
    tables = []
    for target in ("BCMA", "CD19/20"):
        for tp in ("6mo", "1yr"):
            post = df[(df["tp"] == tp) & (df["target"] == target)].set_index(["target", "id", "pathogen3"])
            j = pre[["prot", "raw", "val", "threshold", "kind"]].join(
                post[["prot", "raw", "val"]], how="inner", lsuffix="_pre", rsuffix="_post"
            )
            j = j[j["prot_pre"]].reset_index()
            j["tp"] = tp
            j["lost"] = ~j["prot_post"]
            j["post_recorded_zero"] = j["raw_post"] == 0
            j["fold"] = j["val_post"] / j["val_pre"]
            j["headroom"] = j["raw_pre"] / j["threshold"]
            # Boundary check: a pair is retained exactly when its 6-month to baseline ratio reaches 1 / headroom
            # (6-month titer equal to the cutoff; HiB must exceed it), with the same tolerance as is_protected.
            inv = 1.0 / j["headroom"]
            strict = j["pathogen3"].map(lambda p: THRESHOLDS[p][1])
            retained_by_ratio = (strict & (j["fold"] > inv * (1.0 + 1e-6))) | (~strict & (j["fold"] >= inv * (1.0 - 1e-6)))
            if (retained_by_ratio == j["lost"]).any():
                raise RuntimeError(f"{target} {tp}: lost status disagrees with the 1 / headroom boundary")
            tables.append(j.drop(columns=["val_pre", "val_post"]))
    out = pd.concat(tables, ignore_index=True)
    return out.sort_values(["target", "tp", "id", "pathogen3"]).reset_index(drop=True)


def summarize_pairs(pairs, source_label):
    rows = []
    for target in ("BCMA", "CD19/20"):
        for tp in ("6mo", "1yr"):
            j = pairs[(pairs["target"] == target) & (pairs["tp"] == tp)]
            for subset_name, sub in [("all11", j), ("viral8", j[j["pathogen3"].isin(VIRAL)])]:
                n_pairs = int(len(sub))
                n_lost = int(sub["lost"].sum())
                n_pts = int(sub["id"].nunique())
                prop = n_lost / n_pairs
                w_lo, w_hi = proportion_confint(n_lost, n_pairs, method="wilson")
                b_lo, b_hi = cluster_boot_ci(sub, seed=42, n_boot=10000)
                fold = sub["fold"].to_numpy(dtype=float)
                # Titers are back-transformed from rounded log10 values, so an exact 2-fold change (common for the
                # 2-fold dilution poliovirus titers) can land just either side of 0.5 or 2. Fold thresholds use the
                # same 1e-6 relative tolerance as is_protected so that exact ties count as reaching the threshold.
                tol = 1e-6
                fall_ge = lambda k: fold <= (1.0 / k) * (1.0 + tol)  # noqa: E731
                pt_agg = sub.groupby("id")["lost"].agg(["sum", "count"])
                pt_agg["frac"] = pt_agg["sum"] / pt_agg["count"]
                rows.append(dict(
                    source=source_label, target=target, tp=tp, subset=subset_name,
                    n_patients=n_pts, n_pairs=n_pairs, n_lost=n_lost,
                    loss_prop=round(prop, 6),
                    wilson_lo=round(float(w_lo), 6), wilson_hi=round(float(w_hi), 6),
                    boot_lo=round(b_lo, 6), boot_hi=round(b_hi, 6),
                    median_fold=round(float(np.median(fold)), 6),
                    iqr_lo=round(float(np.percentile(fold, 25)), 6),
                    iqr_hi=round(float(np.percentile(fold, 75)), 6),
                    n_fall_ge2x=int(fall_ge(2.0).sum()),
                    frac_fall_ge2x=round(float(fall_ge(2.0).mean()), 6),
                    n_fall_ge10x=int(fall_ge(10.0).sum()),
                    frac_fall_ge10x=round(float(fall_ge(10.0).mean()), 6),
                    n_fall_ge40x=int(fall_ge(40.0).sum()),
                    frac_fall_ge40x=round(float(fall_ge(40.0).mean()), 6),
                    n_rise_gt1x=int((fold > 1.0 * (1.0 + tol)).sum()),
                    frac_rise_gt1x=round(float((fold > 1.0 * (1.0 + tol)).mean()), 6),
                    n_rise_ge2x=int((fold >= 2.0 * (1.0 - tol)).sum()),
                    frac_rise_ge2x=round(float((fold >= 2.0 * (1.0 - tol)).mean()), 6),
                    pts_lost_ge1=int((pt_agg["sum"] >= 1).sum()),
                    pts_lost_ge50pct=int((pt_agg["frac"] >= 0.5).sum()),
                    pts_lost_all=int((pt_agg["frac"] == 1.0).sum()),
                ))
    return pd.DataFrame(rows)


def main():
    # 1. Calibration control: Fig3a_l (all samples) vs published FigS7a_l (66 cells)
    df_all = prep_sheet("Fig3a_l")
    s7 = pd.read_excel(XL, sheet_name="FigS7a_l")
    s7["tp"] = s7["timepoint"].map(norm_tp)
    cal_rows = []
    for p, p7 in sorted(S7_NAME.items()):
        for target in ("BCMA", "CD19/20"):
            for tp in ("pre", "6mo", "1yr"):
                sub = df_all[(df_all["pathogen3"] == p) & (df_all["target"] == target) & (df_all["tp"] == tp)]
                pub = s7[(s7["pathogen3"] == p7) & (s7["target"] == target) & (s7["tp"] == tp)]
                if len(pub) != 1:
                    raise RuntimeError(f"missing FigS7a_l row for {p7} {target} {tp}")
                den_pub, num_pub = int(pub["den"].iloc[0]), int(pub["num"].iloc[0])
                den_got, num_got = int(len(sub)), int(sub["prot"].sum())
                cal_rows.append(dict(
                    pathogen=p, target=target, tp=tp,
                    den_pub=den_pub, num_pub=num_pub,
                    den_got=den_got, num_got=num_got,
                    den_diff=den_got - den_pub, num_diff=num_got - num_pub,
                ))
    cal = pd.DataFrame(cal_rows)
    cal.to_csv(RES / "calibration_figS7.tsv", sep="\t", index=False)
    if (cal["den_diff"].abs().sum() != 0) or (cal["num_diff"].abs().sum() != 0):
        raise RuntimeError("calibration mismatch against FigS7a_l")

    # 2. Primary analysis: FigS11a_l (no intervening relevant vaccination); sensitivity: Fig3a_l (all)
    df_novax = prep_sheet("FigS11a_l")
    pairs = build_pairs(df_novax)
    # Recorded range per pathogen: the largest fall a titer could register is max / floor ("val" minimum).
    rng_rows = []
    for p, g in df_novax.groupby("pathogen3"):
        rng_rows.append(dict(pathogen=p, n_obs=int(len(g)), n_recorded_zero=int((g["raw"] == 0).sum()),
                             floor=round(float(g["val"].min()), 6), max=round(float(g["raw"].max()), 6),
                             max_recordable_fall=round(float(g["raw"].max() / g["val"].min()), 4)))
    pd.DataFrame(rng_rows).sort_values("pathogen").to_csv(RES / "value_range.tsv", sep="\t", index=False)
    pairs.to_csv(RES / "pairs_baseline_protected.tsv", sep="\t", index=False, float_format="%.6g")
    loss_novax = summarize_pairs(pairs, "FigS11a_l_no_vax")

    pairs_all = build_pairs(df_all)
    loss_all = summarize_pairs(pairs_all, "Fig3a_l_all")
    loss_df = pd.concat([loss_novax, loss_all], ignore_index=True)
    loss_df.to_csv(RES / "loss_summary.tsv", sep="\t", index=False)

    # 3. Direct statistical comparisons BCMA vs CD19/20 (primary no-vax sheet)
    comp_rows = []
    for tp in ("6mo", "1yr"):
        for subset_name in ("all11", "viral8"):
            sub_b = pairs[(pairs["target"] == "BCMA") & (pairs["tp"] == tp)]
            sub_c = pairs[(pairs["target"] == "CD19/20") & (pairs["tp"] == tp)]
            if subset_name == "viral8":
                sub_b = sub_b[sub_b["pathogen3"].isin(VIRAL)]
                sub_c = sub_c[sub_c["pathogen3"].isin(VIRAL)]
            lb, nb = int(sub_b["lost"].sum()), int(len(sub_b))
            lc, nc = int(sub_c["lost"].sum()), int(len(sub_c))
            odds_r, p_fisher = stats.fisher_exact([[lb, nb - lb], [lc, nc - lc]])
            _, p_mwu = stats.mannwhitneyu(sub_b["fold"], sub_c["fold"], alternative="two-sided")
            pt_b = sub_b.groupby("id")["lost"].mean()
            pt_c = sub_c.groupby("id")["lost"].mean()
            _, p_pt_mwu = stats.mannwhitneyu(pt_b, pt_c, alternative="two-sided")
            comp_rows.append(dict(
                tp=tp, subset=subset_name,
                bcma_lost=lb, bcma_n=nb, cd19_lost=lc, cd19_n=nc,
                odds_ratio=round(float(odds_r), 4),
                fisher_p=float(f"{p_fisher:.4e}"),
                fold_mwu_p=float(f"{p_mwu:.4e}"),
                patient_mean_loss_bcma=round(float(pt_b.mean()), 6),
                patient_mean_loss_cd19=round(float(pt_c.mean()), 6),
                patient_mwu_p=float(f"{p_pt_mwu:.4e}"),
            ))
    pd.DataFrame(comp_rows).to_csv(RES / "group_comparisons.tsv", sep="\t", index=False)

    # 4. Patient-level table at 6mo (primary no-vax sheet, all 11 pathogens)
    p6 = pairs[pairs["tp"] == "6mo"]
    pt_rows = []
    for (target, pid), g in p6.groupby(["target", "id"]):
        n_b = int(len(g))
        n_l = int(g["lost"].sum())
        pt_rows.append(dict(
            target=target, id=int(pid), n_baseline_protected=n_b,
            n_lost=n_l, n_retained=n_b - n_l,
            frac_lost=round(n_l / n_b, 6),
            median_fold=round(float(g["fold"].median()), 6),
        ))
    pt_df = pd.DataFrame(pt_rows).sort_values(["target", "frac_lost", "n_lost", "id"], ascending=[True, False, False, True])
    pt_df.to_csv(RES / "patient_6mo.tsv", sep="\t", index=False)

    # 5. Per-pathogen table at 6mo
    pp_rows = []
    for target in ("BCMA", "CD19/20"):
        sub_t = p6[p6["target"] == target]
        for p in sorted(THRESHOLDS):
            g = sub_t[sub_t["pathogen3"] == p]
            n_p = int(len(g))
            n_l = int(g["lost"].sum())
            pp_rows.append(dict(
                target=target, pathogen=p, kind=THRESHOLDS[p][2],
                threshold=THRESHOLDS[p][0], n_pairs=n_p, n_lost=n_l,
                loss_prop=round(n_l / n_p, 6) if n_p else np.nan,
                median_headroom=round(float(g["headroom"].median()), 4) if n_p else np.nan,
                median_fold=round(float(g["fold"].median()), 4) if n_p else np.nan,
            ))
    pd.DataFrame(pp_rows).to_csv(RES / "per_pathogen_6mo.tsv", sep="\t", index=False)

    # 6. Baseline headroom stratification (BCMA 6mo, all 11 pathogens)
    b6 = p6[p6["target"] == "BCMA"].copy()
    hr_rows = []
    for label, lo, hi in [("<3x", 0.0, 3.0), ("3x-10x", 3.0, 10.0), (">=10x", 10.0, 1e12)]:
        # Rounded before binning so that a titer of exactly 3x or 10x its cutoff falls in the upper bin (titers are
        # back-transformed from rounded log10 values, so 0.03 / 0.01 evaluates to 2.99999999877).
        h = b6["headroom"].round(6)
        g = b6[(h >= lo) & (h < hi)]
        n_p, n_l = int(len(g)), int(g["lost"].sum())
        w_lo, w_hi = proportion_confint(n_l, n_p, method="wilson")
        hr_rows.append(dict(
            bin=label, n_pairs=n_p, n_lost=n_l,
            loss_prop=round(n_l / n_p, 6),
            wilson_lo=round(float(w_lo), 6), wilson_hi=round(float(w_hi), 6),
            median_fold=round(float(g["fold"].median()), 6),
        ))
    pd.DataFrame(hr_rows).to_csv(RES / "bcma_6mo_headroom.tsv", sep="\t", index=False)

    # 7. IVIG adversarial sensitivity bounds (counts from Ozog et al. 2026 Supplementary Table 1:
    #    samples within 8 weeks of IVIG were excluded; at 6mo, 3/21 BCMA patients received IVIG
    #    8-16 weeks prior and 4/21 in the prior year; at 1yr, 5/19 in 8-16 weeks and 10/19 in the prior year).
    ivig_rows = []
    for tp, k_8_16, k_1yr in [("6mo", 3, 4), ("1yr", 5, 10)]:
        sub = pairs[(pairs["target"] == "BCMA") & (pairs["tp"] == tp)]
        by_pt = sub.groupby("id")["lost"].agg(n="size", lost="sum")
        by_pt["retained"] = by_pt["n"] - by_pt["lost"]
        by_pt = by_pt.sort_values(["retained", "n"], ascending=[False, False])
        n_tot = int(len(sub))
        n_lost = int(sub["lost"].sum())
        for window, k in [("ivig_8_to_16wk", k_8_16), ("ivig_prior_1yr", k_1yr)]:
            extra = int(by_pt["retained"].iloc[:k].sum())
            wc_lost = n_lost + extra
            ivig_rows.append(dict(
                tp=tp, window=window, k_patients=k,
                observed_lost=n_lost, n_pairs=n_tot,
                extra_reclassified=extra, worst_case_lost=wc_lost,
                worst_case_prop=round(wc_lost / n_tot, 6),
            ))
    pd.DataFrame(ivig_rows).to_csv(RES / "ivig_sensitivity.tsv", sep="\t", index=False)

    print("calibration cells checked (Fig3a_l vs FigS7a_l):", len(cal), "mismatches: 0")
    print(loss_df[["source", "target", "tp", "subset", "n_patients", "n_pairs", "n_lost", "loss_prop", "wilson_lo", "wilson_hi", "boot_lo", "boot_hi", "median_fold", "frac_fall_ge10x", "frac_fall_ge40x"]].to_string(index=False))
    print("\nGroup comparisons:")
    print(pd.DataFrame(comp_rows).to_string(index=False))
    print("\nHeadroom bins (BCMA 6mo):")
    print(pd.DataFrame(hr_rows).to_string(index=False))
    print("\nIVIG worst-case bounds:")
    print(pd.DataFrame(ivig_rows).to_string(index=False))


if __name__ == "__main__":
    main()
