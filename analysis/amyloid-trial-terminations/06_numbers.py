#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounded as displayed).

    python3 -I analysis/amyloid-trial-terminations/06_numbers.py

Reads results/ only. The literature values used for the comparison with Guth 2026 (Table 1) are listed in
cited_numbers.tsv; the counts implied by its rounded percentages are computed here.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES  # noqa: E402

# Guth 2026, Table 1: trials (N) and termination rate by mechanism class (cited_numbers.tsv)
GUTH = {"Amyloid-beta": (153, 0.30), "Tau": (23, 0.26), "Neurotransmitter": (93, 0.23),
        "Neuroinflammation": (22, 0.27), "Metabolic / mitochondrial": (26, 0.15),
        "Neuroprotection / synaptic": (41, 0.17), "Progranulin / sortilin": (1, 0.0), "Vascular": (20, 0.10),
        "Other / novel": (118, 0.16)}


CANCER = (r"cancer|carcinoma|tumou?r|neoplasm|melanoma|lymphoma|leukemia|myeloma|sarcoma|glioblastoma|glioma|"
          r"mesothelioma")


def r2(x):
    return float(round(float(x), 2))


def pct(k, n, d=1):
    return float(round(100 * k / n, d))


def test_row(T, frame, label):
    r = T[(T.frame == frame) & (T.label == label)]
    if len(r) != 1:
        raise RuntimeError(f"expected one row for {frame}/{label}, found {len(r)}")
    r = r.iloc[0]
    return dict(ev1=int(r.ev1), n1=int(r.n1), ev0=int(r.ev0), n0=int(r.n0), pct1=pct(r.ev1, r.n1),
                pct0=pct(r.ev0, r.n0), or_=r2(r.mh_or), lo=r2(r.lo), hi=r2(r.hi), p=float(f"{r.p:.2g}"))


def main():
    T = pd.read_csv(RES / "tests.tsv", sep="\t")
    X = json.loads((RES / "tests_extra.json").read_text())
    meta = json.loads((RES / "fetch_meta.json").read_text())
    rec = json.loads((RES / "recall_summary.json").read_text())
    census = pd.read_csv(RES / "census.tsv", sep="\t", keep_default_na=False, na_values=[""])
    fr = pd.read_csv(RES / "frame.tsv", sep="\t", keep_default_na=False, na_values=[""])
    sr = pd.read_csv(RES / "stop_reasons.tsv", sep="\t", keep_default_na=False, na_values=[""])
    loo = pd.read_csv(RES / "leave_one_out.tsv", sep="\t")
    cr = pd.read_csv(RES / "class_rates.tsv", sep="\t")
    p23 = fr  # frame.tsv holds every Phase 2/3 completed or terminated trial
    F = fr[fr.in_frame.astype(bool)]
    N = {}
    N["data"] = dict(dataTimestamp=meta["dataTimestamp"][0], api_version=meta["api_version"][0],
                     accessed=meta["accessed"][0], n_records_total=int(sum(meta["n_records"].values())),
                     n_drug_trials=int(len(census)), n_p23_ended=int(len(p23)),
                     n_p23_terminated=int(p23.term.sum()), n_frame=int(len(F)), n_class=int((F.P == 1).sum()),
                     n_comparator=int((F.P == 0).sum()),
                     n_removed_soc=int(((p23.P == 0) & p23.soc.astype(bool) & ~p23.nonther.astype(bool)).sum()),
                     n_removed_nonther=int(p23.nonther.astype(bool).sum()),
                     n_offdisease=int((~F.on_disease.astype(bool)).sum()),
                     n_offdisease_parkinsons=int((~F.on_disease.astype(bool) & (F.disease == "Parkinsons")).sum()),
                     n_offdisease_parkinsons_cancer=int(F[~F.on_disease.astype(bool) & (F.disease == "Parkinsons")]
                                                        .nct_id.map(dict(zip(census.nct_id, census.conditions)))
                                                        .fillna("").str.lower().str.contains(CANCER, regex=True)
                                                        .sum()),
                     n_class_ad=int(((F.P == 1) & (F.disease == "Alzheimers")).sum()),
                     n_two_class_ad=int(((F.AS == 1) & (F.disease == "Alzheimers")).sum()),
                     n_two_class_no_year=int(((F.AS == 1) & F.stop_year.isna()).sum()))
    # main contrasts (registry frame, the primary frame)
    N["main"] = test_row(T, "registry", "two classes vs comparator")
    N["full_class"] = test_row(T, "registry", "Aβ/tau/α-synuclein class vs comparator")
    N["remainder"] = test_row(T, "registry", "remaining Aβ/tau/α-synuclein trials (two classes removed)")
    N["tau_syn"] = test_row(T, "registry", "tau and α-synuclein pooled")
    N["sub"] = {s: test_row(T, "registry", f"subclass {s}") for s in
                ["AB_mAb", "AB_secretase", "AB_vaccine", "AB_other", "tau", "synuclein"]}
    ad = test_row(T, "registry", "Alzheimer's disease only")
    N["ad_only"] = ad
    N["ad_ratio"] = r2((ad["ev1"] / ad["n1"]) / (ad["ev0"] / ad["n0"]))
    # share of the analysed Alzheimer's trials and of their terminations that belong to the two classes
    N["ad_share"] = dict(n_trials=ad["n1"] + ad["n0"], n_terminated=ad["ev1"] + ad["ev0"],
                         trials_pct=pct(ad["n1"], ad["n1"] + ad["n0"], 0),
                         terminated_pct=pct(ad["ev1"], ad["ev1"] + ad["ev0"], 0))
    N["crude_ratio_all"] = r2(X["registry"]["crude_ratio"])
    sens = {"sponsor_stratum": "sponsor class added as a stratum", "era_stratum": "start era added as a stratum",
            "industry": "industry-sponsored only", "no_ext": "extension and long-term studies removed",
            "no_business": "business terminations removed",
            "no_cascade": "terminations citing another trial or programme removed",
            "no_ext_cascade": "extensions and cascade terminations removed",
            "no_unstated": "terminations without a stated reason removed",
            "no_symptomatic": "symptomatic-indication titles removed from comparator",
            "vocab": "corrected secretase vocabulary",
            "efficacy_only": "efficacy or futility terminations only (others removed)",
            "safety_only": "safety terminations only (others removed)"}
    N["sens"] = {k: test_row(T, "registry", v) for k, v in sens.items()}
    N["ondisease"] = test_row(T, "ondisease", "two classes vs comparator")
    N["ondisease_ad"] = test_row(T, "ondisease", "Alzheimer's disease only")
    sp = loo[(loo.frame == "registry") & (loo.kind == "sponsor")]
    pg = loo[(loo.frame == "registry") & (loo.kind == "programme") & (loo.left_out != "bapineuzumab+gantenerumab")]
    bg = loo[(loo.frame == "registry") & (loo.left_out == "bapineuzumab+gantenerumab")].iloc[0]
    N["loo"] = dict(sponsor_min=r2(sp.mh_or.min()), sponsor_max=r2(sp.mh_or.max()),
                    sponsor_min_lo=r2(sp.loc[sp.mh_or.idxmin(), "lo"]), n_sponsors=int(len(sp)),
                    programme_min=r2(pg.mh_or.min()), programme_max=r2(pg.mh_or.max()),
                    n_programmes=int(len(pg)), drop_bapi_gante=r2(bg.mh_or), drop_bapi_gante_lo=r2(bg.lo))
    x = X["registry"]
    N["cluster"] = dict(boot_lo=r2(x["boot_lo"]), boot_hi=r2(x["boot_hi"]), boot_n=x["boot_n"],
                        prog_n_class=x["prog_n_class"], prog_n_comp=x["prog_n_comp"],
                        prog_any_class=x["prog_any_class"], prog_any_comp=x["prog_any_comp"],
                        prog_any_class_pct=pct(x["prog_any_class"], x["prog_n_class"], 0),
                        prog_any_comp_pct=pct(x["prog_any_comp"], x["prog_n_comp"], 0),
                        prog_or=r2(x["prog_or"]), prog_lo=r2(x["prog_lo"]), prog_hi=r2(x["prog_hi"]),
                        prog_p=float(f"{x['prog_p']:.2g}"), prog_frac_class=r2(x["prog_frac_class"]),
                        prog_frac_comp=r2(x["prog_frac_comp"]),
                        prog_frac_ratio=float(round(x["prog_frac_class"] / x["prog_frac_comp"], 1)),
                        gee_sponsor_or=r2(x["gee_sponsor"]["o"]), gee_sponsor_lo=r2(x["gee_sponsor"]["lo"]),
                        gee_sponsor_hi=r2(x["gee_sponsor"]["hi"]),
                        gee_programme_lo=r2(x["gee_programme"]["lo"]),
                        gee_programme_hi=r2(x["gee_programme"]["hi"]),
                        term_class=x["term_class"], term_class_programmes=x["term_class_programmes"],
                        term_class_decisions=x["term_class_decisions"], term_class_ext=x["term_class_ext"],
                        term_class_cites=x["term_class_cites"], term_comp=x["term_comp"],
                        term_comp_programmes=x["term_comp_programmes"], term_comp_cites=x["term_comp_cites"],
                        term_comp_cites_pct=pct(x["term_comp_cites"], x["term_comp"], 0),
                        term_class_cites_pct=pct(x["term_class_cites"], x["term_class"], 0))
    N["negctl"] = dict(perm_median=r2(x["perm_median"]), perm_lo=r2(x["perm_lo"]), perm_hi=r2(x["perm_hi"]),
                       perm_n=x["perm_n"], perm_p=float(f"{x['perm_p']:.1g}"))
    # stated reasons: two classes against the Alzheimer's comparator and the whole comparator
    G = F[(F.P == 0) | (F.AS == 1)].merge(sr[["nct_id", "stop_reason", "cites_other"]], on="nct_id", how="left")
    reasons = {}
    for name, g in [("two_classes", G[(G.AS == 1) & (G.term == 1)]),
                    ("comparator_ad", G[(G.AS == 0) & (G.term == 1) & (G.disease == "Alzheimers")]),
                    ("comparator_all", G[(G.AS == 0) & (G.term == 1)])]:
        vc = g.stop_reason.value_counts()
        reasons[name] = {k: int(vc.get(k, 0)) for k in ["efficacy", "other_trial", "safety", "business",
                                                         "enrollment", "other", "not_stated"]}
        reasons[name]["n"] = int(len(g))
        reasons[name]["pct"] = {k: pct(v, len(g), 0) for k, v in reasons[name].items() if k != "n"}
        reasons[name]["results_driven"] = reasons[name]["efficacy"] + reasons[name]["other_trial"]
        reasons[name]["results_driven_pct"] = pct(reasons[name]["results_driven"], len(g), 0)
        reasons[name]["business_enrollment"] = reasons[name]["business"] + reasons[name]["enrollment"]
        reasons[name]["business_enrollment_pct"] = pct(reasons[name]["business_enrollment"], len(g), 0)
    N["reasons"] = reasons
    rv = pd.read_csv(RES / "stop_reason_review_check.tsv", sep="\t")
    N["reason_review"] = dict(n=int(len(rv)), agree_reason=int(rv.agree_reason.sum()),
                              agree_cites=int(rv.agree_cites.sum()))
    N["recall"] = rec
    # approved antibodies in the frame
    N["approved"] = {d: dict(n=int((F.programme == d).sum()), terminated=int(F[F.programme == d].term.sum()))
                     for d in ["lecanemab", "donanemab"]}
    # programmes behind the terminations
    t = F[(F.AS == 1) & (F.term == 1)]
    N["programme_terms"] = {k: int(v) for k, v in t.programme.value_counts().sort_index().items()}
    # class shares with Wilson intervals
    c = cr[cr.frame == "registry"].set_index("cls")
    N["wilson"] = {k: dict(lo=float(round(100 * c.loc[k, "lo"], 1)), hi=float(round(100 * c.loc[k, "hi"], 1)))
                   for k in c.index}
    # Guth 2026 Table 1: counts implied by rounded percentages
    amy_n, amy_r = GUTH["Amyloid-beta"]
    amy_k = int(round(amy_n * amy_r))
    oth = {k: v for k, v in GUTH.items() if k != "Amyloid-beta"}
    oth_n = sum(n for n, _ in oth.values())
    oth_k = sum(int(round(n * r)) for n, r in oth.values())
    o, p = fisher_exact([[amy_k, amy_n - amy_k], [oth_k, oth_n - oth_k]])
    N["guth"] = dict(amyloid_k=amy_k, amyloid_n=amy_n, amyloid_pct=pct(amy_k, amy_n), other_k=oth_k, other_n=oth_n,
                     other_pct=pct(oth_k, oth_n), fisher_or=r2(o), fisher_p=float(f"{p:.1g}"),
                     total=amy_n + oth_n)
    # our Aβ-directed group pooled the way the review pooled it (antibodies, secretase, vaccines, other)
    ab = F[F.cls.isin(["AB_mAb", "AB_secretase", "AB_vaccine", "AB_other"])]
    N["ours_pooled_abeta"] = dict(k=int(ab.term.sum()), n=int(len(ab)), pct=pct(ab.term.sum(), len(ab)))
    # spot check of the exclusion rules, which match generic drug names and fluorine-18 tracer labels: Alzheimer's
    # comparator trials of donepezil under its brand name or code (Aricept, E2020) or of imaging agents labeled with
    # iodine-123, carbon-11, or written "(18F)" stay in the comparator
    missed = r"aricept|e2020|\(18f\)|123i|\[11c\]|\b11c\b|datscan|altropane"
    adc = F[(F.P == 0) & (F.disease == "Alzheimers")]
    mm = adc.interventions.fillna("").str.lower().str.contains(missed, regex=True)
    rest = adc[~mm]
    N["exclusion_spot_check_ad"] = dict(n_missed=int(mm.sum()), n_missed_terminated=int(adc[mm].term.sum()),
                                        comparator_pct=pct(adc.term.sum(), len(adc)),
                                        comparator_pct_without_missed=pct(rest.term.sum(), len(rest)))
    (A / "numbers.json").write_text(json.dumps(N, indent=1, ensure_ascii=False, sort_keys=False) + "\n")
    print(json.dumps({k: N[k] for k in ["data", "main", "ad_only", "cluster", "reasons", "guth"]}, indent=1,
                     ensure_ascii=False))


if __name__ == "__main__":
    main()
