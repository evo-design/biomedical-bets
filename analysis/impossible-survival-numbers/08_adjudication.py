#!/usr/bin/env python3
"""Step 8: combine the calls into adjudicated flags, positive predictive values, agreement, error rates, and
the miss rate.

Categories (for every figure judged): (a) impossible as printed; (b) inconsistent: possible only if the analysis
behind the figure differs from what the record prints (b_type N: the analyzed group differs from the printed N;
b_type analysis: another undocumented difference), and the record does not document it; (c) explained or possible.
Severity a > b > c.

Flags. Each validation-split flag was judged twice, independently (pass 1 and pass 2); items on which the two
judgments differ were judged a third time. Final category: the category given by two of the three judgments, or
(b) if all three differ. A record's category is the most severe final category among its flags of the first two
tiers ("impossible" and "inconsistent"); third-tier flags are tallied separately.

Open reading. Each sampled packet was read in full and figures judged (a) or (b) were reported; each reported
figure was then judged a second time with the same categories, without the first call. A figure is confirmed at the less
severe of the two calls. Hidden positives count as found if a figure reported in a measure that carries a
first- or second-tier flag of that record is confirmed (a) or (b).

Intervals: Wilson 95% for proportions of flagged records and rates; Clopper-Pearson 95% for the miss rate and the
sensitivity of the open reading; Cohen's kappa with 95% intervals from 2,000 bootstrap resamples of records (seed 20261236).

Inputs: reads/*.tsv (the calls), open_coverage.tsv (kind of each confirmed figure in an unflagged record),
DATA/<slug>/packet_keys/*.tsv (written by 07_packets.py), results/all/.
Outputs: results/adjudication_flags.tsv, adjudication_records.tsv, open_reading.tsv, open_hidden.tsv,
adjudication_summary.json.
"""
import csv
import json
import math
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import beta, norm

from common import A, RES, D

KEYS = D / "packet_keys"
READS = A / "reads"
SEV = {"a": 2, "b": 1, "c": 0}
ERR_TIERS = ("impossible", "inconsistent")
Z = float(norm.ppf(0.975))


def tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def wilson(k, n):
    if n == 0:
        return [None, None]
    p = k / n
    c = (p + Z * Z / (2 * n)) / (1 + Z * Z / n)
    h = Z / (1 + Z * Z / n) * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n))
    return [c - h, c + h]


def clopper(k, n):
    lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
    return [lo, hi]


def prop(k, n, method="wilson"):
    return dict(k=k, n=n, p=(k / n if n else None), ci=(wilson(k, n) if method == "wilson" else clopper(k, n)))


def kappa(x, y, cats):
    n = len(x)
    po = sum(a == b for a, b in zip(x, y)) / n
    cx, cy = Counter(x), Counter(y)
    pe = sum(cx[c] * cy[c] for c in cats) / (n * n)
    return (po - pe) / (1 - pe) if pe < 1 else float("nan")


def kappa_boot(groups, f, seed=20261236, reps=2000):
    """groups: list of lists of (x, y) pairs (one list per record); f maps a category to the compared value."""
    pairs = [p for g in groups for p in g]
    cats = sorted({f(c) for p in pairs for c in p})
    est = kappa([f(a) for a, _ in pairs], [f(b) for _, b in pairs], cats)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(reps):
        idx = rng.integers(0, len(groups), len(groups))
        ps = [p for i in idx for p in groups[i]]
        k = kappa([f(a) for a, _ in ps], [f(b) for _, b in ps], cats)
        if not math.isnan(k):
            vals.append(k)
    return dict(kappa=est, ci=[float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))], items=len(pairs),
                records=len(groups), agreement=sum(f(a) == f(b) for a, b in pairs) / len(pairs))


def worst(cats):
    return max(cats, key=lambda c: SEV[c]) if cats else ""


def least(cats):
    return min(cats, key=lambda c: SEV[c])


def main():
    items = tsv(KEYS / "flagged_items.tsv")
    p1 = {(r["packet"], r["item"]): r for r in tsv(READS / "b3_pass1.tsv")}
    p2 = {(r["packet"], r["item"]): r for r in tsv(READS / "b3_pass2.tsv")}
    third_map = {(r["packet"], r["item"]): (r["source_packet"], r["source_item"]) for r in tsv(KEYS / "third_items.tsv")}
    p3 = {third_map[(r["packet"], r["item"])]: r for r in tsv(READS / "b3_third.tsv")}
    for name, d in (("pass 1", p1), ("pass 2", p2)):
        missing = {(r["packet"], r["item"]) for r in items} - set(d)
        if missing:
            raise SystemExit(f"{name}: {len(missing)} items without a call")

    # ---------------------------------------------------------------- final category of every flag
    flags = []
    for r in items:
        k = (r["packet"], r["item"])
        a, b = p1[k], p2[k]
        if a["category"] == b["category"]:
            final, third = a["category"], ""
            bts = [x["b_type"] for x in (a, b) if x["category"] == "b"]
        else:
            if k not in p3:
                raise SystemExit(f"disputed item {k} has no third call")
            t = p3[k]
            third = t["category"]
            final = third if third in (a["category"], b["category"]) else "b"
            bts = [x["b_type"] for x in (a, b, t) if x["category"] == "b"]
        bt = Counter(bts).most_common(1)[0][0] if final == "b" and bts else ""
        flags.append(dict(packet=r["packet"], item=r["item"], nct=r["nct"], frame=r["frame"], rule=r["rule"],
                          tier=r["tier"], reason=r["reason"], measure=r["measure"], cells=r["cells"],
                          pass1=a["category"], pass2=b["category"], third=third, final=final, b_type=bt,
                          reason1=a["reason"], reason2=b["reason"], reason3=p3[k]["reason"] if k in p3 else ""))
    unexpected = set(p3) - {(f["packet"], f["item"]) for f in flags if f["third"]}
    if unexpected:
        raise SystemExit(f"third calls for items that were not disputed: {sorted(unexpected)[:3]}")

    # ---------------------------------------------------------------- records
    recs = {}
    for f in flags:
        r = recs.setdefault((f["frame"], f["nct"]), dict(frame=f["frame"], nct=f["nct"], packet=f["packet"],
                                                         err=[], sec=[], rules=defaultdict(list), measures=set()))
        (r["err"] if f["tier"] in ERR_TIERS else r["sec"]).append(f["final"])
        r["rules"][f["rule"]].append(f["final"])
        if f["tier"] in ERR_TIERS:
            r["measures"].add(int(f["measure"]))
    rec_rows = []
    for (fr, nct), r in sorted(recs.items()):
        rec_rows.append(dict(frame=fr, nct=nct, packet=r["packet"], error_tier=worst(r["err"]),
                             secondary_tier=worst(r["sec"]), n_error_flags=len(r["err"]), n_secondary_flags=len(r["sec"]),
                             rules=",".join(f"{k}:{worst(v)}" for k, v in sorted(r["rules"].items()))))

    screen = tsv(RES / "all" / "records.tsv")
    screenable = Counter(r["frame"] for r in screen if r["split"] == "validation" and r["screenable"] == "1")
    summary = dict(validation_screenable=dict(screenable), flags_read=len(flags), records_read=len(rec_rows),
                   disputed_items=sum(1 for f in flags if f["third"]))
    ppv, rates = {}, {}
    rules_all = sorted({f["rule"] for f in flags})
    for fr in ("primary", "secondary", "both"):
        rr = [r for r in rec_rows if fr in ("both", r["frame"])]
        er = [r for r in rr if r["error_tier"]]
        out = dict(records=len(er),
                   a=prop(sum(r["error_tier"] == "a" for r in er), len(er)),
                   ab=prop(sum(r["error_tier"] in ("a", "b") for r in er), len(er)),
                   b_by_type=dict(Counter(f["b_type"] for f in flags if fr in ("both", f["frame"]) and
                                          f["tier"] in ERR_TIERS and f["final"] == "b")))
        ff = [f for f in flags if fr in ("both", f["frame"]) and f["tier"] in ERR_TIERS]
        out["flags"] = dict(n=len(ff), a=prop(sum(f["final"] == "a" for f in ff), len(ff)),
                            ab=prop(sum(f["final"] in ("a", "b") for f in ff), len(ff)))
        by_rule = {}
        for rule in rules_all:
            rs = [r for r in rr if any(x.startswith(rule + ":") for x in r["rules"].split(","))]
            cats = [next(x.split(":")[1] for x in r["rules"].split(",") if x.startswith(rule + ":")) for r in rs]
            fl = [f for f in flags if fr in ("both", f["frame"]) and f["rule"] == rule]
            if rs:
                by_rule[rule] = dict(records=len(rs), a=prop(cats.count("a"), len(rs)),
                                     ab=prop(cats.count("a") + cats.count("b"), len(rs)),
                                     c=cats.count("c"), flags=len(fl),
                                     flags_a=sum(f["final"] == "a" for f in fl),
                                     flags_ab=sum(f["final"] in ("a", "b") for f in fl))
        out["by_rule"] = by_rule
        sec = [r for r in rr if r["secondary_tier"]]
        out["secondary_tier_records"] = dict(n=len(sec), a=sum(r["secondary_tier"] == "a" for r in sec),
                                             ab=sum(r["secondary_tier"] in ("a", "b") for r in sec),
                                             only_secondary=sum(1 for r in sec if not r["error_tier"]),
                                             only_secondary_a=sum(1 for r in sec if not r["error_tier"] and
                                                                  r["secondary_tier"] == "a"))
        ppv[fr] = out
        n_scr = screenable[fr] if fr != "both" else sum(screenable.values())
        rates[fr] = dict(screenable=n_scr, a=prop(out["a"]["k"], n_scr), ab=prop(out["ab"]["k"], n_scr))
    summary["ppv"] = ppv
    summary["rates"] = rates

    # ---------------------------------------------------------------- agreement between pass 1 and pass 2
    groups = defaultdict(list)
    for f in flags:
        groups[f["packet"]].append((f["pass1"], f["pass2"]))
    g = list(groups.values())
    summary["kappa"] = dict(three_categories=kappa_boot(g, lambda c: c),
                            a_vs_not=kappa_boot(g, lambda c: c == "a"),
                            ab_vs_c=kappa_boot(g, lambda c: c in ("a", "b")))
    ge = defaultdict(list)
    for f in flags:
        if f["tier"] in ERR_TIERS:
            ge[f["packet"]].append((f["pass1"], f["pass2"]))
    summary["kappa_error_tier"] = dict(three_categories=kappa_boot(list(ge.values()), lambda c: c))

    # ---------------------------------------------------------------- open reading
    op = {r["packet"]: r for r in tsv(KEYS / "open_packets.tsv")}
    first = tsv(READS / "b4_first.tsv")
    if {r["packet"] for r in first} != set(op):
        raise SystemExit("open-reading calls do not cover the open packets")
    cmap = {(r["packet"], r["item"]): (r["source_packet"], r["source_figure"]) for r in tsv(KEYS / "confirm_items.tsv")}
    conf = {cmap[(r["packet"], r["item"])]: r for r in tsv(READS / "b4_confirm.tsv")}
    open_rows = []
    for r in first:
        if r["figure"] == "0":
            continue
        k = (r["packet"], r["figure"])
        if k not in conf:
            raise SystemExit(f"reported figure {k} has no confirmation call")
        c2 = conf[k]["category"]
        o = op[r["packet"]]
        open_rows.append(dict(packet=r["packet"], figure=r["figure"], nct=o["nct"], frame=o["frame"], kind=o["kind"],
                              om=r["om"], group=r["group"], row=r["row"], value=r["value"], first=r["category"],
                              first_b_type=r["b_type"], second=c2, second_b_type=conf[k]["b_type"],
                              confirmed=least([r["category"], c2]), reason1=r["reason"],
                              reason2=conf[k]["reason"]))
    # kinds of the confirmed figures in unflagged records, and the rule (if any) that targets each kind
    with open(A / "open_coverage.tsv") as f:
        cov = {(r["nct"], r["figure"]): r for r in csv.DictReader((x for x in f if not x.startswith("#")),
                                                                  delimiter="\t")}
    conf_unflagged = {(x["nct"], x["figure"]) for x in open_rows if x["kind"] == "unflagged" and
                      x["confirmed"] in ("a", "b")}
    if set(cov) != conf_unflagged:
        raise SystemExit(f"open_coverage.tsv does not match the confirmed figures: missing "
                         f"{sorted(conf_unflagged - set(cov))[:3]}, extra {sorted(set(cov) - conf_unflagged)[:3]}")
    for x in open_rows:
        c = cov.get((x["nct"], x["figure"]))
        x["kind_of_error"], x["rule"] = (c["kind"], c["rule"]) if c else ("", "")
    open_summary = {}
    for fr in ("primary", "secondary"):
        pk = [p for p, o in op.items() if o["frame"] == fr and o["kind"] == "unflagged"]
        pool = int(next(o["pool"] for o in op.values() if o["frame"] == fr and o["kind"] == "unflagged"))
        rows = [x for x in open_rows if x["packet"] in set(pk)]
        ka = len({x["packet"] for x in rows if x["confirmed"] == "a"})
        kab = len({x["packet"] for x in rows if x["confirmed"] in ("a", "b")})
        ma, mab = prop(ka, len(pk), "exact"), prop(kab, len(pk), "exact")
        caught_a, caught_ab = ppv[fr]["a"]["k"], ppv[fr]["ab"]["k"]
        est = {}
        for key, m, caught in (("a", ma, caught_a), ("ab", mab, caught_ab)):
            miss = [pool * m["p"], pool * m["ci"][0], pool * m["ci"][1]]
            est[key] = dict(missed_records=miss)
        # all records of the frame with a confirmed (a) figure: flagged and confirmed, flagged only by a third-tier
        # rule and confirmed, and the estimate for records without a flag
        n_scr = screenable[fr]
        sec_only_a = ppv[fr]["secondary_tier_records"]["only_secondary_a"]
        sec_only = {"a": sec_only_a,
                    "ab": sum(1 for r in rec_rows if r["frame"] == fr and not r["error_tier"] and
                              r["secondary_tier"] in ("a", "b"))}
        for key, caught in (("a", caught_a), ("ab", caught_ab)):
            tot = [caught + sec_only[key] + x for x in est[key]["missed_records"]]
            est[key]["secondary_only_confirmed"] = sec_only[key]
            est[key]["total_records"] = tot
            est[key]["total_rate"] = [t / n_scr for t in tot]
            est[key]["missed_rate"] = [x / n_scr for x in est[key]["missed_records"]]
            # shares of all records with a confirmed figure (the same total as above): flagged by the primary and copy
            # rules, and flagged by any rule including the comparisons between measures
            est[key]["share_caught"] = [caught / t if t > 0 else None for t in tot]
            est[key]["share_flagged_any"] = [(caught + sec_only[key]) / t if t > 0 else None for t in tot]
        conf = [x for x in rows if x["confirmed"] in ("a", "b")]
        kinds = Counter(x["kind_of_error"] for x in conf)
        open_summary[fr] = dict(read=len(pk), pool=pool, reported_figures=len(rows),
                                reported_records=len({x["packet"] for x in rows}), miss_a=ma, miss_ab=mab,
                                estimate=est, confirmed_figures=len(conf),
                                confirmed_figures_a=sum(x["confirmed"] == "a" for x in conf),
                                records_with_rule_target=len({x["packet"] for x in conf if not x["rule"].startswith("none")}),
                                kinds=dict(sorted(kinds.items())))
    # hidden positives
    rec_cat = {(r["frame"], r["nct"]): r for r in rec_rows}
    hidden = []
    for p, o in op.items():
        if o["kind"] != "hidden":
            continue
        rc = recs[(o["frame"], o["nct"])]
        b3 = rec_cat[(o["frame"], o["nct"])]["error_tier"]
        found = any(x["packet"] == p and int(x["om"]) in rc["measures"] and x["confirmed"] in ("a", "b")
                    for x in open_rows)
        reported = any(x["packet"] == p for x in open_rows)
        hidden.append(dict(packet=p, nct=o["nct"], frame=o["frame"], b3=b3, found=found, reported=reported))
    pos = [h for h in hidden if h["b3"] in ("a", "b")]
    open_summary["hidden"] = dict(n=len(hidden), confirmed_by_flag_reading=len(pos),
                                  sensitivity=prop(sum(h["found"] for h in pos), len(pos), "exact"),
                                  any_report_among_confirmed=sum(h["reported"] for h in pos),
                                  found_among_not_confirmed=sum(h["found"] for h in hidden if h not in pos))
    summary["open_reading"] = open_summary

    # ---------------------------------------------------------------- outputs
    def write(name, rows, cols):
        with open(RES / name, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    write("adjudication_flags.tsv", flags, ["frame", "nct", "packet", "item", "rule", "tier", "reason", "measure",
                                            "cells", "pass1", "pass2", "third", "final", "b_type", "reason1",
                                            "reason2", "reason3"])
    write("adjudication_records.tsv", rec_rows, ["frame", "nct", "packet", "error_tier", "secondary_tier",
                                                 "n_error_flags", "n_secondary_flags", "rules"])
    write("open_reading.tsv", sorted(open_rows, key=lambda x: (x["frame"], x["kind"], x["nct"], int(x["figure"]))),
          ["frame", "kind", "nct", "packet", "figure", "om", "group", "row", "value", "first", "first_b_type",
           "second", "second_b_type", "confirmed", "kind_of_error", "rule", "reason1", "reason2"])
    write("open_hidden.tsv", sorted(hidden, key=lambda x: x["nct"]), ["frame", "nct", "packet", "b3", "reported", "found"])
    (RES / "adjudication_summary.json").write_text(json.dumps(summary, indent=1))
    p = ppv["primary"]
    print(f"primary: {p['records']} flagged records; (a) {p['a']['k']} ({p['a']['p']:.3f}), (a)+(b) {p['ab']['k']}; "
          f"rate (a) {rates['primary']['a']['p']:.4f} of {rates['primary']['screenable']}")
    print(f"kappa {summary['kappa']['three_categories']['kappa']:.3f}; disputed {summary['disputed_items']}")
    for fr in ("primary", "secondary"):
        o = open_summary[fr]
        print(f"open {fr}: read {o['read']}, miss (a) {o['miss_a']['k']}, (a)+(b) {o['miss_ab']['k']}")
    print(f"hidden: {open_summary['hidden']['sensitivity']}")


if __name__ == "__main__":
    main()
