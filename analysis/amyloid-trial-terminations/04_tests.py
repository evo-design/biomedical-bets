#!/usr/bin/env python3
"""Termination contrasts, sensitivity analyses, programme clustering and controls.

    python3 -I analysis/amyloid-trial-terminations/04_tests.py

Reads results/frame.tsv and results/stop_reasons.tsv. Two frames:
  registry   every Phase 2/3 completed or terminated trial in the frame (primary frame)
  ondisease  the same without trials whose conditions and titles do not name their disease group
Writes results/tests.tsv (one row per contrast), results/programmes.tsv, results/bootstrap.tsv,
results/permutation.tsv, results/class_rates.tsv, results/leave_one_out.tsv and results/tests_extra.json.
All random draws use fixed seeds.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.genmod.cov_struct import Independence
from statsmodels.genmod.families import Binomial
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.proportion import proportion_confint

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES, mh, mh_from_tables  # noqa: E402

N_BOOT = 2000
N_PERM = 2000
SUBS = ["AB_mAb", "AB_secretase", "AB_vaccine", "AB_other", "tau", "synuclein"]


def load():
    f = pd.read_csv(RES / "frame.tsv", sep="\t", keep_default_na=False, na_values=[""])
    s = pd.read_csv(RES / "stop_reasons.tsv", sep="\t")
    f = f.merge(s[["nct_id", "stop_reason", "cites_other"]], on="nct_id", how="left", validate="one_to_one")
    f["stop_reason"] = f.stop_reason.fillna("completed")
    f["cites_other"] = f.cites_other.fillna(False).astype(bool)
    for c in ["in_frame", "on_disease", "AS_vocab", "P_vocab", "ext", "sympt_ind", "soc", "nonther"]:
        f[c] = f[c].astype(bool)
    f = f[f.in_frame].copy().reset_index(drop=True)
    f.index = f.index.astype(object)
    return f


def two_class(F):
    """Frame for the two-class contrast: the two classes against the comparator (other class trials dropped)."""
    return F[(F.P == 0) | (F.AS == 1)].copy()


def programme_table(G, grp="AS"):
    A = G.groupby("programme").agg(cls=(grp, "max"), n=("term", "size"), t=("term", "sum"),
                                   dis=("disease", lambda s: s.value_counts().sort_index().idxmax())).reset_index()
    A["any"] = (A.t > 0).astype(int)
    A["frac"] = A.t / A.n
    A["logn"] = np.log(A.n)
    A["dis"] = A.dis.replace({"Huntingtons": "Other", "Genetic_Epilepsy_Neurogenetic": "Other"})
    return A.sort_values(["cls", "programme"], ascending=[False, True]).reset_index(drop=True)


def boot_programmes(G, grp="AS", seed=15, nrep=N_BOOT):
    """Resample programmes with replacement; MH odds ratio (disease x phase) of each resample."""
    G = G.copy()
    G["stratum"] = G.disease + "|" + G.phase
    strata = sorted(G.stratum.unique())
    progs = sorted(G.programme.unique())
    pi = {p: i for i, p in enumerate(progs)}
    si = {s: i for i, s in enumerate(strata)}
    arr = np.zeros((len(progs), len(strata), 4))
    cell = np.where(G[grp] == 1, np.where(G.term == 1, 0, 1), np.where(G.term == 1, 2, 3))
    np.add.at(arr, (G.programme.map(pi).values, G.stratum.map(si).values, cell), 1)
    rng = np.random.default_rng(seed)
    out = np.empty(nrep)
    for r in range(nrep):
        w = np.bincount(rng.integers(0, len(progs), len(progs)), minlength=len(progs)).astype(float)
        out[r] = mh_from_tables(np.tensordot(w, arr, axes=1))
    return out


def permute_within_strata(G, grp="AS", seed=1515, nrep=N_PERM):
    """Negative control: shuffle class labels within disease x phase strata; MH odds ratio of each shuffle."""
    G = G.copy().reset_index(drop=True)
    G["stratum"] = G.disease + "|" + G.phase
    strata = sorted(G.stratum.unique())
    idx = [np.where(G.stratum.values == s)[0] for s in strata]
    lab = G[grp].values
    term = G.term.values
    rng = np.random.default_rng(seed)
    out = np.empty(nrep)
    for r in range(nrep):
        tabs = np.zeros((len(strata), 4))
        for k, ii in enumerate(idx):
            l2 = rng.permutation(lab[ii])
            t2 = term[ii]
            tabs[k] = [((l2 == 1) & (t2 == 1)).sum(), ((l2 == 1) & (t2 == 0)).sum(),
                       ((l2 == 0) & (t2 == 1)).sum(), ((l2 == 0) & (t2 == 0)).sum()]
        out[r] = mh_from_tables(tabs)
    return out


def run_frame(F, fname, rows, extra):
    def add(label, df, grp="AS", strata=("disease", "phase"), group="main"):
        r = mh(df, grp, strata)
        r.update(frame=fname, label=label, group=group, strata="+".join(strata), grp=grp)
        rows.append(r)
        return r

    G = two_class(F)
    add("two classes vs comparator", G)
    add("Aβ/tau/α-synuclein class vs comparator", F, grp="P")
    for s in SUBS:
        add(f"subclass {s}", F[(F.P == 0) | (F.cls == s)], grp="P", group="subclass")
    add("remaining Aβ/tau/α-synuclein trials (two classes removed)", F[(F.P == 0) | (F.AS == 0)], grp="P",
        group="subclass")
    add("tau and α-synuclein pooled", F[(F.P == 0) | F.cls.isin(["tau", "synuclein"])], grp="P", group="subclass")
    # sensitivity analyses on the two-class contrast
    add("Alzheimer's disease only", G[G.disease == "Alzheimers"], strata=("phase",), group="sens")
    add("sponsor class added as a stratum", G, strata=("disease", "phase", "spons"), group="sens")
    add("start era added as a stratum", G, strata=("disease", "phase", "era"), group="sens")
    add("industry-sponsored only", G[G.spons == "IND"], group="sens")
    add("extension and long-term studies removed", G[~G.ext], group="sens")
    add("business terminations removed", G[G.stop_reason != "business"], group="sens")
    add("terminations citing another trial or programme removed", G[~G.cites_other], group="sens")
    add("extensions and cascade terminations removed", G[~G.ext & ~G.cites_other], group="sens")
    add("terminations without a stated reason removed", G[G.stop_reason != "not_stated"], group="sens")
    add("symptomatic-indication titles removed from comparator", G[(G.AS == 1) | ~G.sympt_ind], group="sens")
    Gv = F[(F.P_vocab == 0) | (F.AS_vocab == 1)].copy()
    Gv["ASv"] = Gv.AS_vocab.astype(int)
    add("corrected secretase vocabulary", Gv, grp="ASv", group="sens")
    add("efficacy or futility terminations only (others removed)",
        G[(G.term == 0) | (G.stop_reason == "efficacy")], group="reason")
    add("safety terminations only (others removed)", G[(G.term == 0) | (G.stop_reason == "safety")], group="reason")

    # leave one sponsor out (ten largest lead sponsors in the two-class frame); leave out each class programme that
    # has a terminated trial (programmes without one can only raise the odds ratio when dropped)
    loo = []
    for sp in G.lead_sponsor.value_counts().sort_index().sort_values(ascending=False, kind="stable").index[:10]:
        r = mh(G[G.lead_sponsor != sp], "AS")
        loo.append(dict(frame=fname, kind="sponsor", left_out=sp, mh_or=r["mh_or"], lo=r["lo"], hi=r["hi"], p=r["p"]))
    tprog = sorted(G[(G.AS == 1) & (G.term == 1)].programme.unique())
    for pg in tprog:
        r = mh(G[G.programme != pg], "AS")
        loo.append(dict(frame=fname, kind="programme", left_out=pg, mh_or=r["mh_or"], lo=r["lo"], hi=r["hi"],
                        p=r["p"]))
    r = mh(G[~G.programme.isin(["bapineuzumab", "gantenerumab"])], "AS")
    loo.append(dict(frame=fname, kind="programme", left_out="bapineuzumab+gantenerumab", mh_or=r["mh_or"],
                    lo=r["lo"], hi=r["hi"], p=r["p"]))

    # programme clustering
    bs = boot_programmes(G)
    bs = bs[np.isfinite(bs)]
    A = programme_table(G)
    m = smf.logit("any ~ cls + logn + C(dis)", data=A).fit(disp=0)
    ci = np.exp(m.conf_int().loc["cls"]).values
    a1, a0 = A[A.cls == 1], A[A.cls == 0]
    a1b, a0b = a1[a1.n >= 2], a0[a0.n >= 2]
    fo, fp = fisher_exact([[int(a1b["any"].sum()), len(a1b) - int(a1b["any"].sum())],
                           [int(a0b["any"].sum()), len(a0b) - int(a0b["any"].sum())]])
    X = G.copy()
    X["dis"] = X.disease.replace({"Huntingtons": "Other", "Genetic_Epilepsy_Neurogenetic": "Other"})
    gee = {}
    for cl in ["programme", "lead_sponsor"]:
        X["g"] = pd.factorize(X[cl], sort=True)[0]
        Xs = X.sort_values(["g", "nct_id"]).reset_index(drop=True)
        mg = smf.gee("term ~ AS + C(dis) + C(phase)", groups="g", data=Xs, family=Binomial(),
                     cov_struct=Independence()).fit()
        lo, hi = np.exp(mg.conf_int().loc["AS"]).values
        gee[cl] = dict(o=float(np.exp(mg.params["AS"])), lo=float(lo), hi=float(hi), p=float(mg.pvalues["AS"]),
                       n_clusters=int(Xs.g.nunique()))
    perm = permute_within_strata(G)
    perm = perm[np.isfinite(perm)]
    obs = mh(G, "AS")["mh_or"]
    t = G[(G.AS == 1) & (G.term == 1)]
    tc = G[(G.AS == 0) & (G.term == 1)]
    extra[fname] = dict(
        boot_lo=float(np.percentile(bs, 2.5)), boot_hi=float(np.percentile(bs, 97.5)),
        boot_median=float(np.median(bs)), boot_n=int(len(bs)),
        prog_n_class=int(len(a1)), prog_n_comp=int(len(a0)),
        prog_any_class=int(a1["any"].sum()), prog_any_comp=int(a0["any"].sum()),
        prog_or=float(np.exp(m.params["cls"])), prog_lo=float(ci[0]), prog_hi=float(ci[1]),
        prog_p=float(m.pvalues["cls"]),
        prog_frac_class=float(a1.frac.mean()), prog_frac_comp=float(a0.frac.mean()),
        prog_frac_mwu_p=float(mannwhitneyu(a1.frac, a0.frac).pvalue),
        prog2_any_class=int(a1b["any"].sum()), prog2_n_class=int(len(a1b)),
        prog2_any_comp=int(a0b["any"].sum()), prog2_n_comp=int(len(a0b)), prog2_fisher_or=float(fo),
        prog2_fisher_p=float(fp),
        gee_programme=gee["programme"], gee_sponsor=gee["lead_sponsor"],
        perm_median=float(np.median(perm)), perm_lo=float(np.percentile(perm, 2.5)),
        perm_hi=float(np.percentile(perm, 97.5)), perm_p=float((np.sum(perm >= obs) + 1) / (len(perm) + 1)),
        perm_n=int(len(perm)),
        term_class=int(len(t)), term_class_programmes=int(t.programme.nunique()),
        term_class_decisions=int(t.groupby(["programme", "stop_year"]).ngroups),
        term_class_ext=int(t.ext.sum()), term_class_cites=int(t.cites_other.sum()),
        term_comp=int(len(tc)), term_comp_programmes=int(tc.programme.nunique()),
        term_comp_cites=int(tc.cites_other.sum()),
        crude_ratio=float((t.shape[0] / (G.AS == 1).sum()) / (tc.shape[0] / (G.AS == 0).sum())),
        n_frame=int(len(F)), n_comp=int((F.P == 0).sum()),
    )
    return A, bs, perm, loo


def main():
    F0 = load()
    frames = {"registry": F0, "ondisease": F0[F0.on_disease].copy()}
    rows, extra, loos = [], {}, []
    for fname, F in frames.items():
        A, bs, perm, loo = run_frame(F, fname, rows, extra)
        loos += loo
        A.assign(frame=fname).to_csv(RES / f"programmes_{fname}.tsv", sep="\t", index=False)
        pd.DataFrame({"draw": np.arange(len(bs)), "mh_or": bs}).to_csv(RES / f"bootstrap_{fname}.tsv", sep="\t",
                                                                       index=False)
        pd.DataFrame({"draw": np.arange(len(perm)), "mh_or": perm}).to_csv(RES / f"permutation_{fname}.tsv",
                                                                           sep="\t", index=False)
    T = pd.DataFrame(rows)[["frame", "group", "label", "grp", "strata", "ev1", "n1", "ev0", "n0", "n_strata",
                            "mh_or", "lo", "hi", "p"]]
    T.to_csv(RES / "tests.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(loos).to_csv(RES / "leave_one_out.tsv", sep="\t", index=False, float_format="%.6g")
    # terminated share by class with Wilson intervals (both frames)
    cr = []
    for fname, F in frames.items():
        groups = [(s, F[F.cls == s]) for s in SUBS] + [("two_classes", F[F.AS == 1]), ("comparator", F[F.P == 0]),
                                                      ("comparator_ad", F[(F.P == 0) & (F.disease == "Alzheimers")]),
                                                      ("full_class", F[F.P == 1])]
        for name, g in groups:
            k, n = int(g.term.sum()), len(g)
            lo, hi = proportion_confint(k, n, method="wilson")
            cr.append(dict(frame=fname, cls=name, terminated=k, n=n, share=k / n, lo=lo, hi=hi))
    pd.DataFrame(cr).to_csv(RES / "class_rates.tsv", sep="\t", index=False, float_format="%.6g")
    # stop reasons by group (on-disease frame and registry frame)
    sr = []
    for fname, F in frames.items():
        G = two_class(F)
        for grp, g in [("two_classes", G[G.AS == 1]), ("comparator", G[G.AS == 0])]:
            tt = g[g.term == 1]
            for k, v in tt.stop_reason.value_counts().sort_index().items():
                sr.append(dict(frame=fname, group=grp, stop_reason=k, n=int(v), n_term=len(tt)))
    pd.DataFrame(sr).to_csv(RES / "stop_reason_counts.tsv", sep="\t", index=False)
    (RES / "tests_extra.json").write_text(json.dumps(extra, indent=1, sort_keys=True) + "\n")
    with pd.option_context("display.width", 220, "display.max_colwidth", 60):
        print(T[["frame", "label", "ev1", "n1", "ev0", "n0", "mh_or", "lo", "hi", "p"]].round(4).to_string())
    print(json.dumps(extra, indent=1))


if __name__ == "__main__":
    main()
