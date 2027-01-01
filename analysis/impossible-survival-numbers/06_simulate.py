#!/usr/bin/env python3
"""Step 6: behavior of the screen on simulated trials, run end to end through rules.screen_record.

    python 06_simulate.py full     # requires the frozen rules (04_freeze.py); writes results/sim_*
    python 06_simulate.py quick [reps_small reps_large cox_reps]
                                   # a run with the current rules (small by default); writes results/sim_quick/

Correct output. Each simulated trial has two arms of N and 2N participants (hazard ratio 0.7 for the larger arm),
exponential death (median 12 months) and progression (median 6 months) times, uniform accrual over 24 months,
analysis at 36 months, exponential dropout at none, 10% or 40% a year, and times in whole days. Overall survival (OS)
and progression-free survival (PFS) are summarized by KM rates at 6, 12, 18, 24 and 36 months with Greenwood
intervals under one of five transformations, KM medians with band-based intervals, and Cox hazard ratios (Efron
ties, Wald intervals). Each trial is printed in 40 ways (five interval types; percentages with 0, 1 or 2 decimals
or proportions with 3; time points as rows of one measure or as separate measures) and every printing is screened
as a record in the ClinicalTrials.gov layout. A rate beyond the last follow-up is printed as NA. Every flag on these
records is a false flag.

Cox intervals. Separately, two-arm trials with 10 to 250 participants an arm, hazard ratios 0.5, 0.7 and 1, with
or without two strata, times in days or in whole months (ties), Breslow or Efron ties, Wald or profile-likelihood
intervals, printed with 2 or 3 decimals.

Planted errors. In each correct trial, each error type below is planted once in a printing chosen at random, and
the error counts as detected if the screen raises a flag that the unmodified printing did not raise. Errors act on
the smaller arm, except where noted. "n_smaller" is not an error in the estimates: the printed N of the smaller arm
is 1 to ceil(N/10) below the analyzed cohort, as when a record lists a different population.

Outputs: sim_correct.tsv, sim_correct_examples.tsv, sim_cox.tsv, sim_planted.tsv, sim_summary.json.
"""
import copy
import csv
import json
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np

import rules
import survsim as ss
from common import RES, z_for

SEED = 20261228
NS = list(range(2, 31)) + [40, 50, 75, 100, 150, 200, 300, 500]
DROPOUT = {"none": 0.0, "moderate": 0.10, "heavy": 0.40}
FORMATS = {"pct0": ("percentage of participants", 100.0, 0), "pct1": ("percentage of participants", 100.0, 1),
           "pct2": ("percentage of participants", 100.0, 2), "prop3": ("proportion of participants", 1.0, 3)}
LAYOUTS = ("rows", "separate")
LANDMARKS = ss.LANDMARKS_M
DPM = ss.DAYS_PER_MONTH
Z95 = z_for(95)
Z90 = z_for(90)
ERRORS = ["digit_typo", "rows_swapped", "limit_swap", "narrow_ci_x2", "narrow_ci_x4", "ci_level_90_as_95",
          "pct_as_prop", "prop_as_pct", "copy_arm", "copy_endpoint", "hr_narrow_x2", "hr_narrow_x4", "n_smaller"]
BUCKETS = [(2, 10), (11, 25), (26, 100), (101, 500)]
EP_TITLE = {"os": "Overall Survival", "pfs": "Progression-Free Survival"}


def bucket(n):
    return next(f"{a}-{b}" for a, b in BUCKETS if a <= n <= b)


# ------------------------------------------------------------------------------------------------ one trial
def make_trial(n, dropout, seed):
    rng = np.random.default_rng(seed)
    arms = {}
    for g, size, hr in (("A", n, 1.0), ("B", 2 * n, 0.7)):
        (ot, oe), (pt, pe) = ss.simulate_arm(rng, size, dropout_per_year=dropout, hr=hr)
        arms[g] = dict(N=size, os=(ot, oe), pfs=(pt, pe), fit_os=ss.km_fit(ot, oe), fit_pfs=ss.km_fit(pt, pe))
    cox = {}
    for ep in ("os", "pfs"):
        t = np.concatenate([arms["A"][ep][0], arms["B"][ep][0]])
        e = np.concatenate([arms["A"][ep][1], arms["B"][ep][1]])
        x = np.concatenate([np.zeros(arms["A"]["N"]), np.ones(arms["B"]["N"])])
        cox[ep] = ss.cox_fit(t, e, x, ties="efron") if e.sum() > 0 else (float("nan"), float("nan"))
    return dict(arms=arms, cox=cox, n=n)


def rate_cell(arm, ep, t_days, kind, fmt, gw_div=1.0, z=Z95):
    """Printed (value, lower, upper) of the KM rate at t_days, or NA beyond the last follow-up."""
    time_, event = arm[ep]
    fit = arm["fit_" + ep]
    s, gw = ss.km_at(fit, t_days)
    if t_days > time_.max() and s > 0:
        return ("NA", "NA", "NA")
    _, scale, dec = FORMATS[fmt]
    v = ss.rnd(scale * s, dec)
    if s <= 0:
        return (v, "NA", "NA")
    if s >= 1:
        return (v, v, v)
    lo, hi = ss.km_ci(s, gw / gw_div, kind, z)
    return (v, ss.rnd(scale * lo, dec), ss.rnd(scale * hi, dec))


def median_cell(arm, ep, kind, dec):
    fit = arm["fit_" + ep]
    if len(fit[0]) == 0:
        return ("NA", "NA", "NA")
    med = ss.km_median(fit)
    lo, hi = ss.median_ci(fit, Z95, kind)
    f = lambda d: "NA" if d is None else ss.rnd(d / DPM, dec)
    return (f(med), f(lo), f(hi))


def hr_cell(beta, se, dec, se_div=1.0):
    if not (np.isfinite(beta) and np.isfinite(se)):
        return ("NA", "NA", "NA")
    s = se / se_div
    return (ss.rnd(math.exp(beta), dec), ss.rnd(math.exp(beta - Z95 * s), dec), ss.rnd(math.exp(beta + Z95 * s), dec))


def tables(tr, kind, fmt):
    """Printed cells of one printing of a trial."""
    unit, _, dec = FORMATS[fmt]
    tdec = 1 if fmt in ("pct0", "pct1") else 2
    hdec = 2 if fmt in ("pct0", "pct1") else 3
    tb = dict(kind=kind, fmt=fmt, unit={"os": unit, "pfs": unit}, N={g: a["N"] for g, a in tr["arms"].items()},
              rates={}, medians={}, hr={})
    for ep in ("os", "pfs"):
        tb["rates"][ep] = {g: [rate_cell(a, ep, m * DPM, kind, fmt) for m in LANDMARKS] for g, a in tr["arms"].items()}
        tb["medians"][ep] = {g: median_cell(a, ep, kind, tdec) for g, a in tr["arms"].items()}
        tb["hr"][ep] = hr_cell(*tr["cox"][ep], hdec)
    return tb


def build(tb, layout, nct="NCT99999999"):
    groups = ["A", "B"]
    ms = []
    for ep in ("os", "pfs"):
        rows = tb["rates"][ep]
        if layout == "rows":
            ms.append(ss.rate_measure(f"{EP_TITLE[ep]} Rate", tb["unit"][ep], groups,
                                      [f"{m} months" for m in LANDMARKS], rows))
        else:
            for j, m in enumerate(LANDMARKS):
                ms.append(ss.rate_measure(f"{EP_TITLE[ep]} Rate at {m} Months", tb["unit"][ep], groups, [""],
                                          {g: [rows[g][j]] for g in groups}))
    for ep in ("os", "pfs"):
        h = tb["hr"][ep]
        an = [] if h[0] == "NA" else [ss.hr_analysis(groups, *h)]
        ms.append(ss.median_measure(EP_TITLE[ep], groups, tb["medians"][ep], analyses=an))
    return ss.make_record(nct, ms, dict(tb["N"]))


def screen(rec):
    fl, info = rules.screen_record(rec)
    return fl, info


def flag_keys(fl, tiers):
    return {(f["rule"], f["measure"], f["cells"], f["reason"]) for f in fl if f["tier"] in tiers}


# ------------------------------------------------------------------------------------------------ planted errors
def _defined(cells, j):
    v, lo, hi = cells[j]
    return v != "NA" and lo != "NA" and hi != "NA" and lo != hi


def plant(err, tr, rng):
    """Return (printing tables with the error, its unmodified tables, arm size used for the bucket) or None."""
    kinds = list(ss.CI_KINDS)
    kind = rng.choice(kinds)
    if err == "pct_as_prop":
        fmt = rng.choice(["pct0", "pct1"])
    elif err == "prop_as_pct":
        fmt = "prop3"
    else:
        fmt = rng.choice(list(FORMATS))
    base = tables(tr, kind, fmt)
    tb = copy.deepcopy(base)
    A = tr["arms"]["A"]
    n = A["N"]
    os_a = tb["rates"]["os"]["A"]
    ok = [j for j in range(len(LANDMARKS)) if _defined(os_a, j)]
    _, scale, dec = FORMATS[fmt]
    if err == "digit_typo":
        if not ok:
            return None
        j = rng.choice(ok)
        v = os_a[j][0]
        pos = [i for i, ch in enumerate(v) if ch.isdigit()]
        i = rng.choice(pos)
        new = rng.choice([d for d in "0123456789" if d != v[i]])
        s = v[:i] + new + v[i + 1:]
        val = float(s)
        if val > scale:
            return None
        os_a[j] = (f"{val:.{dec}f}", os_a[j][1], os_a[j][2])
    elif err == "rows_swapped":
        pairs = [j for j in range(len(LANDMARKS) - 1) if os_a[j][0] != "NA" and os_a[j + 1][0] != "NA"]
        if not pairs:
            return None
        j = rng.choice(pairs)
        os_a[j], os_a[j + 1] = os_a[j + 1], os_a[j]
    elif err == "limit_swap":
        if not ok:
            return None
        j = rng.choice(ok)
        os_a[j] = (os_a[j][0], os_a[j][2], os_a[j][1])
    elif err in ("narrow_ci_x2", "narrow_ci_x4", "ci_level_90_as_95"):
        if not ok:
            return None
        j = rng.choice(ok)
        gw_div, z = {"narrow_ci_x2": (4.0, Z95), "narrow_ci_x4": (16.0, Z95), "ci_level_90_as_95": (1.0, Z90)}[err]
        os_a[j] = rate_cell(A, "os", LANDMARKS[j] * DPM, kind, fmt, gw_div=gw_div, z=z)
    elif err == "pct_as_prop":
        for g in ("A", "B"):
            tb["rates"]["os"][g] = [tuple(x if x == "NA" else ss.rnd(float(x) / 100, dec + 2) for x in c)
                                    for c in tb["rates"]["os"][g]]
    elif err == "prop_as_pct":
        for g in ("A", "B"):
            tb["rates"]["os"][g] = [tuple(x if x == "NA" else ss.rnd(float(x) * 100, 1) for x in c)
                                    for c in tb["rates"]["os"][g]]
    elif err == "copy_arm":
        tb["rates"]["os"]["B"] = list(os_a)
    elif err == "copy_endpoint":
        tb["rates"]["pfs"]["A"] = list(os_a)
    elif err in ("hr_narrow_x2", "hr_narrow_x4"):
        b, se = tr["cox"]["os"]
        if not (np.isfinite(b) and np.isfinite(se)):
            return None
        hdec = 2 if fmt in ("pct0", "pct1") else 3
        tb["hr"]["os"] = hr_cell(b, se, hdec, se_div=2.0 if err == "hr_narrow_x2" else 4.0)
    elif err == "n_smaller":
        k = int(rng.integers(1, math.ceil(n / 10) + 1))
        if n - k < 1:
            return None
        tb["N"]["A"] = n - k
    if tb == base:
        return None
    return tb, base, n


# ------------------------------------------------------------------------------------------------ workers
def trial_task(args):
    n, dname, rep, do_plant = args
    seed = [SEED, n, list(DROPOUT).index(dname), rep]
    tr = make_trial(n, DROPOUT[dname], seed)
    correct = defaultdict(Counter)
    examples = []
    for kind in ss.CI_KINDS:
        for fmt in FORMATS:
            tb = tables(tr, kind, fmt)
            for layout in LAYOUTS:
                fl, info = screen(build(tb, layout))
                c = correct[(n, dname, kind, fmt, layout)]
                c["records"] += 1
                c["km_cells"] += info["n_km_cells_with_N"]
                c["time_cells"] += info["n_time_cells"]
                c["hr_cells"] += info["n_hr"]
                tiers = {f["tier"] for f in fl}
                for tier in ("impossible", "inconsistent", "secondary"):
                    c[f"records_flagged_{tier}"] += int(tier in tiers)
                for f in fl:
                    c[f"flags_{f['rule']}"] += 1
                    if len(examples) < 5:
                        examples.append(dict(n=n, dropout=dname, rep=rep, ci_kind=kind, fmt=fmt, layout=layout,
                                             rule=f["rule"], tier=f["tier"], reason=f["reason"], cells=f["cells"],
                                             detail=f["detail"]))
    planted = []
    if do_plant:
        rng = np.random.default_rng(seed + [1])
        for err in ERRORS:
            p = plant(err, tr, rng)
            if p is None:
                planted.append(dict(error=err, n=n, dropout=dname, applicable=0))
                continue
            tb, base, n_arm = p
            fl0, _ = screen(build(base, "rows"))
            fl1, _ = screen(build(tb, "rows"))
            new = {k: flag_keys(fl1, k) - flag_keys(fl0, k) for k in
                   (("impossible",), ("impossible", "inconsistent"), ("impossible", "inconsistent", "secondary"))}
            planted.append(dict(error=err, n=n, dropout=dname, applicable=1,
                                det_impossible=int(bool(new[("impossible",)])),
                                det_imp_or_incons=int(bool(new[("impossible", "inconsistent")])),
                                det_any=int(bool(new[("impossible", "inconsistent", "secondary")])),
                                rules=",".join(sorted({k[0] for k in new[("impossible", "inconsistent",
                                                                           "secondary")]}))))
    return correct, examples, planted


COX_N = [10, 20, 50, 100, 250]
COX_HR = [0.5, 0.7, 1.0]


def cox_task(args):
    n, hr, strat, tunit, rep = args
    seed = [SEED, 7, n, COX_HR.index(hr), int(strat), int(tunit == "months"), rep]
    rng = np.random.default_rng(seed)
    t, e, x, s = [], [], [], []
    for sv, med in ((0, 12.0), (1, 24.0)) if strat else ((0, 12.0),):
        size = n // 2 if strat else n
        for xv, h in ((0, 1.0), (1, hr)):
            (ot, oe), _ = ss.simulate_arm(rng, size, median_os_m=med, dropout_per_year=0.1, hr=h)
            if tunit == "months":
                ot = np.ceil(ot / DPM)
            t.append(ot), e.append(oe), x.append(np.full(size, float(xv))), s.append(np.full(size, sv))
    t, e, x, s = map(np.concatenate, (t, e, x, s))
    out = Counter()
    n_arm = len(t) // 2
    for ties in ("breslow", "efron"):
        b, se = ss.cox_fit(t, e, x, strata=s if strat else None, ties=ties)
        if not np.isfinite(b):
            out[(ties, "none", 0, "not_estimable")] += 1
            continue
        ivs = {"wald": (b - Z95 * se, b + Z95 * se),
               "profile": ss.cox_profile_ci(b, se, t, e, x, Z95, strata=s if strat else None, ties=ties)}
        for method, (lo, hi) in ivs.items():
            for dec in (2, 3):
                h = (ss.rnd(math.exp(b), dec), ss.rnd(math.exp(lo), dec), ss.rnd(math.exp(hi), dec))
                m = ss.median_measure("Overall Survival", ["A", "B"], {"A": ("NA", "NA", "NA"),
                                                                       "B": ("NA", "NA", "NA")},
                                      analyses=[ss.hr_analysis(["A", "B"], *h)])
                fl, info = screen(ss.make_record("NCT99999998", [m], {"A": n_arm, "B": n_arm}))
                key = (ties, method, dec)
                out[key + ("printed",)] += 1
                out[key + ("screened",)] += info["n_hr"]
                for f in fl:
                    out[key + ("flag_" + f["rule"],)] += 1
    return (n, hr, strat, tunit), out


# ------------------------------------------------------------------------------------------------ main
def main(mode):
    if mode not in ("full", "quick"):
        raise SystemExit("usage: 06_simulate.py full|quick")
    if mode == "full":
        import frozen
        fr = frozen.check()
        out_dir, reps_small, reps_large, cox_reps = RES, 400, 150, 100
    else:
        fr = None
        out_dir, reps_small, reps_large, cox_reps = RES / "sim_quick", 6, 2, 4
        if len(sys.argv) == 5:
            reps_small, reps_large, cox_reps = map(int, sys.argv[2:5])
    out_dir.mkdir(parents=True, exist_ok=True)
    ncpu = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 1))
    t0 = time.time()
    tasks = [(n, d, r, True) for n in NS for d in DROPOUT for r in range(reps_small if n <= 30 else reps_large)]
    random.Random(SEED).shuffle(tasks)
    correct = defaultdict(Counter)
    examples, planted = [], []
    with Pool(ncpu) as pool:
        for c, ex, pl in pool.imap_unordered(trial_task, tasks, chunksize=4):
            for k, v in c.items():
                correct[k].update(v)
            examples += ex
            planted += pl
        print(f"{len(tasks)} trials in {time.time() - t0:.0f} s", flush=True)
        cox_tasks = [(n, hr, st, tu, r) for n in COX_N for hr in COX_HR for st in (False, True)
                     for tu in ("days", "months") for r in range(cox_reps)]
        cox = defaultdict(Counter)
        for key, c in pool.imap_unordered(cox_task, cox_tasks, chunksize=2):
            for k, v in c.items():
                cox[key + k[:-1]][k[-1]] += v
        print(f"{len(cox_tasks)} Cox trials in {time.time() - t0:.0f} s", flush=True)

    # correct output
    flag_cols = [f"flags_{r}" for r in rules.RULES]
    cols = ["n", "dropout", "ci_kind", "fmt", "layout", "records", "km_cells", "time_cells", "hr_cells",
            "records_flagged_impossible", "records_flagged_inconsistent", "records_flagged_secondary"] + flag_cols
    with open(out_dir / "sim_correct.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for k in sorted(correct):
            w.writerow(list(k) + [correct[k][c] for c in cols[5:]])
    tot = Counter()
    for c in correct.values():
        tot.update(c)
    ex_cols = ["n", "dropout", "rep", "ci_kind", "fmt", "layout", "rule", "tier", "reason", "cells", "detail"]
    with open(out_dir / "sim_correct_examples.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ex_cols, delimiter="\t")
        w.writeheader()
        per_rule = Counter()
        for x in sorted(examples, key=lambda x: (x["rule"], x["n"], x["rep"])):
            per_rule[x["rule"]] += 1
            if per_rule[x["rule"]] <= 40:
                w.writerow(x)

    # Cox intervals
    cox_cols = ["n_per_arm", "hr", "strata", "time_unit", "ties", "ci", "decimals", "printed", "screened"] + \
               [f"flag_{r}" for r in rules.RULES]
    cox_tot = Counter()
    with open(out_dir / "sim_cox.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cox_cols)
        for k in sorted(cox, key=str):
            if k[5] == "none":
                continue
            w.writerow(list(k) + [cox[k][c] for c in cox_cols[7:]])
            cox_tot.update(cox[k])
    not_est = sum(cox[k]["not_estimable"] for k in cox if k[5] == "none")

    # planted errors
    pl_rows = []
    for err in ERRORS:
        for bkt in [f"{a}-{b}" for a, b in BUCKETS]:
            sub = [p for p in planted if p["error"] == err and bucket(p["n"]) == bkt]
            app = [p for p in sub if p["applicable"]]
            rule_ct = Counter(r for p in app for r in p["rules"].split(",") if r)
            pl_rows.append(dict(error=err, arm_size=bkt, trials=len(sub), planted=len(app),
                                detected_impossible=sum(p["det_impossible"] for p in app),
                                detected_impossible_or_inconsistent=sum(p["det_imp_or_incons"] for p in app),
                                detected_any=sum(p["det_any"] for p in app),
                                rules=";".join(f"{r}:{c}" for r, c in rule_ct.most_common())))
    with open(out_dir / "sim_planted.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pl_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(pl_rows)

    summary = dict(
        mode=mode, rules_version=rules.RULES_VERSION, frozen_at=(fr or {}).get("frozen_at"), seed=SEED,
        trials=len(tasks), correct_records=tot["records"], correct_km_cells=tot["km_cells"],
        correct_time_cells=tot["time_cells"], correct_hr_cells=tot["hr_cells"],
        correct_records_flagged=dict(impossible=tot["records_flagged_impossible"],
                                     inconsistent=tot["records_flagged_inconsistent"],
                                     secondary=tot["records_flagged_secondary"]),
        correct_flags_by_rule={r: tot[f"flags_{r}"] for r in rules.RULES},
        cox_printed=cox_tot["printed"], cox_screened=cox_tot["screened"], cox_not_estimable=not_est,
        cox_flags_by_rule={r: cox_tot[f"flag_{r}"] for r in rules.RULES},
        planted={f"{r['error']}|{r['arm_size']}": [r["planted"], r["detected_impossible"],
                                                    r["detected_impossible_or_inconsistent"], r["detected_any"]]
                 for r in pl_rows},
        planted_columns=["planted", "detected_impossible", "detected_impossible_or_inconsistent", "detected_any"],
        )
    (out_dir / "sim_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k != "planted"}, indent=1))
    print(f"{time.time() - t0:.0f} s")
    for r in pl_rows:
        if r["planted"]:
            print(f"{r['error']:18s} {r['arm_size']:8s} planted {r['planted']:6d} impossible "
                  f"{r['detected_impossible'] / r['planted']:.3f} +copy {r['detected_impossible_or_inconsistent'] / r['planted']:.3f}"
                  f" any {r['detected_any'] / r['planted']:.3f}  {r['rules'][:80]}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
