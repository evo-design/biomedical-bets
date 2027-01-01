"""Step 04. Is the SON poison exon used more in trisomy 21 cells, and do control poison exons stay put?

Data: recount3 junction counts (step 02) for 10 SRA studies of trisomy 21 (T21) and disomic (D21) human cells.
Runs are summed within each unit (an individual, or one culture or library for single-genome comparisons) and grouped
into 13 cohorts. Cohorts that share donors or one genome pair form a donor group; the meta-analysis takes one cohort per donor
group (the one with the smallest standard error).

SON: quasi-binomial GLM of exit-junction reads over the denominator (all reads at its donor and acceptor), T21 versus
D21 with units as observations (plus a study term for the merged white-blood-cell cohort); random-effects
(DerSimonian-Laird) meta-analysis over donor groups.
Controls in each cohort (pooled counts per karyotype, both arms with denominator >= 50): CCLE copy-number-responsive
poison-exon junctions on other chromosomes, other responsive junctions on chromosome 21, and non-responsive NSE
junctions on chromosome 21 and elsewhere. Dose check: chromosome 21 share of reads at control junctions (log2 T21/D21;
an extra copy without compensation gives log2 1.5 = 0.585).

Outputs: results/t21_samples.tsv, results/t21_cohorts.tsv, results/t21_meta.tsv, and the per-junction shifts behind the
control summaries in $BB_DATA/poison-exon-dosage/t21_junction_shifts.tsv (large, not kept in the repository)
"""
import re

import numpy as np
import pandas as pd
import scipy.stats as st

from common import BIG, RES, irls_binom, read_md, dersimonian_laird, jid

SON_EXIT = "chr21:33572631-33573307:+"
MIN_POOLED = 50


def attr(s, key):
    m = re.search(re.escape(key) + r";;([^|]+)", str(s))
    return m.group(1) if m else ""


def sample_sheet():
    rows = []

    def add(p, df, cohort, group, kary, unit, cov=""):
        for r, k, u in zip(df.rail_id, kary, unit):
            rows.append(dict(project=p, rail_id=int(r), cohort=cohort, group=group, karyotype=k, unit=str(u), cov=cov))

    md = read_md("SRP039348")
    md["src"] = md.sample_attributes.map(lambda s: attr(s, "source_name"))
    md["k"] = np.where(md.sample_attributes.str.contains("Trisomy 21"), "T21", "D21")
    x = md[md.src.str.contains("unrelated individual")]
    add("SRP039348", x, "Fibroblasts, unrelated donors (Letourneau)", "Geneva unrelated", x.k, x.sample_title)
    x = md[md.src.str.contains("fetal primary fibroblasts")]
    add("SRP039348", x, "Fibroblasts, discordant twins (Letourneau)", "Geneva twins", x.k, x.sample_title)
    md = read_md("SRP032928")
    md["k"] = np.where(md.sample_attributes.str.contains("Trisomy 21"), "T21", "D21")
    add("SRP032928", md, "Stem cells, discordant twins (Hibaoui)", "Geneva twins", md.k, md.sample_title)
    md = read_md("SRP113668")
    md["k"] = np.where(md.sample_attributes.str.contains("ploidy;;trisomic"), "T21", "D21")
    x = md[~md.sample_attributes.str.contains("Neurons")]
    add("SRP113668", x, "Stem cells, isogenic (Gonzales)", "Gonzales isogenic", x.k, x.sample_title)
    x = md[md.sample_attributes.str.contains("Neurons")]
    add("SRP113668", x, "Neurons, isogenic (Gonzales)", "Gonzales isogenic", x.k, x.sample_title)
    md = read_md("SRP072769")
    md["k"] = np.where(md.sample_title.str.startswith("Trisomic"), "T21", "D21")
    md["u"] = md.sample_title.str.replace(r", replicate \d+", "", regex=True)
    x = md[md.sample_title.str.contains("Fibroblast")]
    add("SRP072769", x, "Fibroblasts (Sullivan)", "Colorado fibroblasts", x.k, x.u)
    x = md[md.sample_title.str.contains("Lymphoblast")]
    add("SRP072769", x, "Lymphoblastoid lines (Sullivan)", "Colorado lymphoblastoid", x.k, x.u)
    md = read_md("SRP078912")
    md["k"] = np.where(md.sample_title.str.startswith("Trisomic"), "T21", "D21")
    md["u"] = md.sample_title.str.extract(r"\[([A-Z0-9]+_[A-Z0-9]+)")[0]
    x = md[md.sample_title.str.contains("Monocyte")]
    add("SRP078912", x, "Monocytes (Sullivan)", "Colorado blood donors", x.k, x.u)
    x = md[md.sample_title.str.contains("T cells")]
    add("SRP078912", x, "T cells (Sullivan)", "Colorado blood donors", x.k, x.u)
    for p in ["SRP188973", "SRP188969"]:
        md = read_md(p)
        k = md.sample_attributes.map(lambda s: attr(s, "karyotype"))
        add(p, md, "White blood cells (Human Trisome Project)", "Human Trisome Project", k, md.sample_title, cov=p)
    # SRP187586 (control-siRNA fibroblasts from the same laboratory) is not used: its runs carry junction counts
    # identical to those of SRP186520, so they are the same sequencing data deposited twice.
    md = read_md("SRP186520")
    k = np.where(md.sample_attributes.str.contains("condition;;Trisomic"), "T21", "D21")
    u = [kk + "_" + attr(s, "age") for kk, s in zip(k, md.sample_attributes)]
    add("SRP186520", md, "Fibroblasts (Nixon)", "Nixon fibroblasts", k, u)
    md = read_md("SRP174927")
    x = md[md.sample_title.isin(["Di-DS3, +Shh+Pur,D14", "Tri-DS3, +Shh+Pur,D14"])]
    # each karyotype is one library (one SRA experiment) sequenced in four runs, so the unit is the experiment: one
    # trisomic and one disomic unit, which give a shift but no test of their own
    add("SRP174927", x, "Neural progenitors, isogenic (Xu)", "Xu isogenic",
        np.where(x.sample_title.str.startswith("Tri"), "T21", "D21"), x.experiment_acc)
    md = read_md("SRP131623")
    k = np.where(md.sample_attributes.str.contains("karyotype;;Trisomy 21"), "T21", "D21")
    add("SRP131623", md, "Interneurons (Huo)", "Huo interneurons", k, md.rail_id)
    S = pd.DataFrame(rows)
    if not set(S.karyotype) <= {"T21", "D21"}:
        raise RuntimeError(f"unexpected karyotype labels: {set(S.karyotype)}")
    return S.sort_values(["cohort", "karyotype", "unit", "rail_id"]).reset_index(drop=True)


def main():
    S = sample_sheet()
    S.to_csv(RES / "t21_samples.tsv", sep="\t", index=False)
    T = pd.read_csv(RES / "nmd_junctions.tsv", sep="\t")
    T["jid"] = jid(T)
    resp = set(pd.read_csv(RES / "ccle_responsive.tsv", sep="\t").jid)
    cls = {}
    for r in T.itertuples():
        if r.set != "NSE":
            cls[r.jid] = "ctrl_chr21" if r.chrom == "chr21" else "ctrl_other"
        elif r.jid == SON_EXIT:
            cls[r.jid] = "SON"
        elif r.jid in resp:
            cls[r.jid] = "resp_chr21" if r.chrom == "chr21" else "resp_other"
        else:
            cls[r.jid] = "nse_chr21" if r.chrom == "chr21" else "nse_other"
    cohorts, shifts = [], []
    data = {p: np.load(BIG / "counts" / f"{p}.npz") for p in sorted(S.project.unique())}
    for c, g in S.groupby("cohort", sort=True):
        units = g.groupby(["karyotype", "unit", "cov"], sort=True)
        n_list, d_list, lab, cov = [], [], [], []
        jids = None
        for (k, u, cv), gg in units:
            nsum = dsum = 0
            for p, ggg in gg.groupby("project"):
                z = data[p]
                idx = np.where(np.isin(z["rail_id"], ggg.rail_id.to_numpy()))[0]
                if len(idx) != len(ggg):
                    raise RuntimeError(f"{c}: {len(ggg) - len(idx)} runs of {p} missing from counts")
                nsum = nsum + z["NUM"][:, idx].astype(float).sum(1)
                dsum = dsum + z["DEN"][:, idx].astype(float).sum(1)
                if jids is None:
                    jids = z["jid"]
                elif not np.array_equal(jids, z["jid"]):
                    raise RuntimeError("junction order differs between projects")
            n_list.append(nsum)
            d_list.append(dsum)
            lab.append(1.0 if k == "T21" else 0.0)
            cov.append(cv)
        N, D, y = np.array(n_list), np.array(d_list), np.array(lab)
        jcls = np.array([cls.get(j, "SON_other") for j in jids])
        si = np.where(jids == SON_EXIT)[0][0]
        n, d = N[:, si], D[:, si]
        ok = d > 0
        X = np.column_stack([np.ones(ok.sum()), y[ok]])
        covs = sorted(set(cov))
        if len(covs) > 1:
            X = np.column_stack([X] + [(np.array(cov)[ok] == cv).astype(float) for cv in covs[1:]])
        b, cv_, phi, df = irls_binom(n[ok], d[ok], X)
        if df >= 1:
            se = float(np.sqrt(cv_[1, 1] * phi))
            p = float(2 * st.t.sf(abs(b[1] / se), df))
        else:  # one unit per arm: no replicate variance, so no standard error or test
            print(f"WARNING {c}: {ok.sum()} units for {X.shape[1]} parameters; shift reported without a test", flush=True)
            se = p = np.nan
        nT, dT = N[y == 1].sum(0), D[y == 1].sum(0)
        nD, dD = N[y == 0].sum(0), D[y == 0].sum(0)
        okp = (dT >= MIN_POOLED) & (dD >= MIN_POOLED)
        dl = np.log((nT + 0.5) / (dT - nT + 0.5)) - np.log((nD + 0.5) / (dD - nD + 0.5))
        for j in np.where(okp)[0]:
            shifts.append(dict(cohort=c, jid=jids[j], cls=jcls[j], dlogit=dl[j], share_d21=nD[j] / dD[j],
                               share_t21=nT[j] / dT[j], den_d21=dD[j], den_t21=dT[j]))
        ro = okp & (jcls == "resp_other")
        ctrl = np.isin(jcls, ["ctrl_other", "ctrl_chr21"])
        chr21 = np.array([j.startswith("chr21:") for j in jids])
        frac21 = D[:, ctrl & chr21].sum(1) / D[:, ctrl & ~chr21].sum(1)
        cohorts.append(dict(
            cohort=c, group=g.group.iat[0], n_t21=int((y == 1).sum()), n_d21=int((y == 0).sum()),
            runs=len(g), son_share_d21=nD[si] / dD[si], son_share_t21=nT[si] / dT[si], son_exit_reads=int(N[:, si].sum()),
            son_dlogit=float(b[1]), son_se=se, son_p=p, son_df=int(df), son_pooled_dlogit=float(dl[si]),
            resp_other_n=int(ro.sum()), resp_other_median=float(np.median(dl[ro])) if ro.any() else np.nan,
            resp_other_q25=float(np.quantile(dl[ro], 0.25)) if ro.any() else np.nan,
            resp_other_q75=float(np.quantile(dl[ro], 0.75)) if ro.any() else np.nan,
            son_percentile_vs_resp_other=float((dl[ro] < dl[si]).mean()) if ro.any() else np.nan,
            chr21_dose_log2=float(np.log2(frac21[y == 1].mean() / frac21[y == 0].mean()))))
    C = pd.DataFrame(cohorts)
    C.to_csv(RES / "t21_cohorts.tsv", sep="\t", index=False, float_format="%.6g")
    Sh = pd.DataFrame(shifts).sort_values(["cohort", "jid"])
    Sh.to_csv(BIG / "t21_junction_shifts.tsv", sep="\t", index=False, float_format="%.5g")
    # one cohort per donor group (smallest SE; a cohort without a test only when its group has no other) for the sign
    # test, and a random-effects meta-analysis over the groups with a standard error
    grp = C.sort_values("son_se", na_position="last").drop_duplicates("group").sort_values("cohort")
    pick = grp[grp.son_se.notna()]
    est, se, p, tau2, i2 = dersimonian_laird(pick.son_dlogit, pick.son_se)
    meta = {"groups": len(grp), "groups_positive": int((grp.son_dlogit > 0).sum()),
            "groups_tested": len(pick),
            "groups_p_lt_0.05_positive": int(((grp.son_p < 0.05) & (grp.son_dlogit > 0)).sum()),
            "cohorts": len(C), "cohorts_positive": int((C.son_dlogit > 0).sum()),
            "sign_test_p_groups": float(st.binomtest(int((grp.son_dlogit > 0).sum()), len(grp), 0.5,
                                                     alternative="greater").pvalue),
            "re_groups": len(pick), "re_dlogit": est, "re_se": se, "re_p": p, "re_tau2": tau2, "re_i2": i2,
            "re_ci_lo": est - 1.959964 * se, "re_ci_hi": est + 1.959964 * se,
            "picked": ";".join(pick.cohort)}
    # control classes pooled over cohorts: median per-cohort median shift
    for k in ["resp_other", "resp_chr21", "nse_chr21", "nse_other", "ctrl_other", "ctrl_chr21"]:
        x = Sh[Sh.cls == k].groupby("cohort").dlogit.median()
        meta[f"{k}_median_of_cohort_medians"] = float(x.median()) if len(x) else np.nan
        meta[f"{k}_cohorts_positive"] = int((x > 0).sum())
    meta["son_above_all_resp_other_cohorts"] = int((C.son_percentile_vs_resp_other == 1.0).sum())
    meta["son_percentile_median"] = float(C.son_percentile_vs_resp_other.median())
    M = pd.DataFrame({"key": list(meta), "value": [meta[k] for k in meta]})
    M.to_csv(RES / "t21_meta.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(C[["cohort", "n_t21", "n_d21", "son_share_d21", "son_share_t21", "son_dlogit", "son_se", "son_p",
             "resp_other_median", "son_percentile_vs_resp_other", "chr21_dose_log2"]].to_string(), flush=True)
    print(M.to_string(), flush=True)


if __name__ == "__main__":
    main()
