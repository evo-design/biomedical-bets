"""The screen: rule parameters and the rules applied to one record.

Rules of the first tier test necessary conditions for an ordinary, unweighted Kaplan-Meier (KM) estimate from a
fixed cohort with right censoring, or for a model-based Cox interval; a flag means the printed figure cannot be true
as printed under the record's own labels. The rule of the second tier ("copy") marks figures that are possible but
improbable. Rules of the third tier ("secondary") compare separate measures, which may come from separate analyses
or data cutoffs; they are reported separately.

PARAMS is fixed by 04_freeze.py before any validation-split record is screened.
"""
import itertools
import math
import re

from common import (half_unit, z_for, window_outside_range, window_off_support, nearest_attainable,
                    max_se_from_interval, greenwood_floor, hr_info_bound, label_residual, norm_title, extract_cells,
                    screenable, time_unit_days, outcome_measures, parse_num, PCT_UNIT, FRAC_UNIT, SURV_TITLE)

RULES_VERSION = "isn-screen-1.0"

PARAMS = dict(
    grid_nmax=25,                    # exact-support rule for groups of at most this size
    truncation=True,                 # a printed value may be rounded or truncated: window [v - t, v + 2t)
    greenwood_factor=0.9,            # flag when the widest compatible SE is below this multiple of the floor
    hr_min_groups=2,                 # the information bound needs a two-group comparison
    copy_min_cells=2,                # identical estimate-and-limits cells needed for a copy flag
    copy_min_events=10,              # and at least this many events implied by N(1 - S) at one of them
    secondary_time_tol=0.03,         # relative time tolerance for median-versus-landmark and PFS-versus-OS
    km_param_types=["NUMBER", "MEDIAN", ""],
    exclude_estimator=(r"cumulative incidence|competing risk|relative surviv|net surviv|conditional surviv|bayes|"
                       r"posterior|credible|weibull|(?<!non)(?<!non-)(?<!semi-)(?<!semi)parametric|cure model|"
                       r"weighted|restricted mean|nelson|aalen|crude incidence"),
    event_text=(r"\b(died|death|deaths|dead|deceased|mortality|incidence)\b|with (an? )?(events?|progression|relapse|"
                r"recurrence|disease progression)\b(?![- ]?free)|who (progressed|relapsed|recurred|had (an? )?(events?|"
                r"progression|relapse|recurrence))|\bprogressed\b|\brelapsed\b"),
    subset_text=(r"at risk|available data|data available|with data|for whom data (were|was) (collected|available)|"
                 r"assessed for|assessed at|evaluable at|remained|"
                 r"still (on|in) (the )?study|not every (patient|participant|subject)|not all (patients|participants|"
                 r"subjects) had|analy[sz]ed (per|at each|for each) time ?point|number analy[sz]ed (at|per|for) each|"
                 r"number of (patients|participants|subjects)[^.;]{0,80}\b(who|that|those) (are|were) (still )?(alive|"
                 r"disease[- ]free|event[- ]free|progression[- ]free|free of|at risk|in follow)"),
    hr_exclude_method=(r"bayes|posterior|credible|robust|sandwich|bootstrap|weight|iptw|propensity|historical|"
                       r"external control|matched|meta-analy|interaction|frailty"),
    landmark_text=r"landmark",
    larger_population_text=r"\bn\s*=\s*(\d+)|\b(\d+) (participants|patients|subjects)\b",
    other_population_text=(r"\bITT\b|intent(ion)?[- ]to[- ]treat|all (randomi[sz]ed|treated|enrolled|patients|"
                           r"participants)|full analysis|overall population|entire|pooled|combined|whole"),
    nr_text=(r"not reached|not estimable|not been reached|was not reached|not yet reached|could not be (estimated|"
             r"calculated)|not calculable|insufficient number of|\bNR\b|\bNE\b|not evaluable|not able to be "
             r"(estimated|calculated)"),
)

TIER = dict(range="impossible", grid="impossible", monotone="impossible", interval="impossible",
            greenwood="impossible", hr_info="impossible", unit="impossible", fraction="impossible",
            copy="inconsistent", monotone_across="secondary", median_landmark="secondary",
            pfs_above_os="secondary")
RULES = list(TIER)


def _rx(key):
    return re.compile(PARAMS[key], re.I)


def _cell(c):
    v = c.get("value_str")
    lim = ""
    if c.get("lo_str") is not None or c.get("hi_str") is not None:
        lim = f" ({c.get('lo_str')}, {c.get('hi_str')})"
    lab = c.get("cls", "") + (" / " + c["cat"] if c.get("cat") else "")
    return f"OM{c['measure']}|{c.get('group', '')}|{lab.strip(' /')}|{v}{lim}|N={c.get('N')}"


FRACTION_PATTERNS = [
    re.compile(r"(?<![\d.])(\d+(?:\.\d+)?)\s*%\s*\(\s*(\d+)\s*(?:/|of|out of)\s*(\d+)\s*\)", re.I),     # p% (k/n)
    re.compile(r"(?<![\d.])(\d+)\s*(?:/|of|out of)\s*(\d+)\s*(?:[a-z]+\s*){0,2}\(\s*(\d+(?:\.\d+)?)\s*%\s*\)",
               re.I),                                                                               # k/n (p%)
]


def _res(text):
    """Label residual without endpoint abbreviations."""
    return re.sub(r"\b(os|pfs|efs|dfs|rfs|ttp)\b", " ", label_residual(text)).strip()


def _pct(p, scale):
    return (p[0] * scale, half_unit(p[1]) * scale)


def screen_record(study):
    """Return (flags, info) for one record. flags: list of dicts (record, outcome, cells, rule, reason)."""
    rates, times, hrs = extract_cells(study)
    nct = study["protocolSection"]["identificationModule"]["nctId"]
    enrollment = (study["protocolSection"].get("designModule", {}).get("enrollmentInfo") or {}).get("count")
    flags = []
    excl, event, subset = _rx("exclude_estimator"), _rx("event_text"), _rx("subset_text")
    trunc = 2.0 if PARAMS["truncation"] else 1.0

    def add(rule, reason, cells, detail, measure, title):
        flags.append(dict(nct=nct, rule=rule, tier=TIER[rule], reason=reason, measure=measure,
                          measure_title=title, cells=" ; ".join(_cell(c) for c in cells), detail=detail))

    # ---------------------------------------------------------------- rate cells: scope and scale
    by_measure = {}
    for c in rates:
        by_measure.setdefault(c["measure"], []).append(c)
    unit_bad, km_ok_measure, scale_of = set(), {}, {}
    for m, cs in by_measure.items():
        c0 = cs[0]
        vals = c0["unit_values"]
        unit = c0["unit"]
        km_type = (c0["param_type"] or "").upper() in PARAMS["km_param_types"]
        not_km = bool(excl.search(c0["title"] + " " + c0["text"])) or bool(event.search(c0["title"] + " " + unit))
        km_ok_measure[m] = km_type and not not_km
        if PCT_UNIT.search(unit):
            scale_of[m] = 1.0
            if km_ok_measure[m] and vals and max(vals + c0["unit_limits"]) <= 1 and any(0 < v < 1 for v in vals):
                unit_bad.add(m)
                add("unit", "proportions_under_percent_unit", cs[:3],
                    f"unit '{unit}' but every value is at most 1: " + ", ".join(f"{x:g}" for x in vals[:8]), m,
                    c0["title"])
        elif FRAC_UNIT.search(unit):
            scale_of[m] = 100.0
            if km_ok_measure[m] and vals and max(vals) > 1:
                unit_bad.add(m)
                big = [c for c in cs if c["v"] is not None and c["v"][0] > 1]
                add("unit", "percentages_under_fraction_unit", big[:3],
                    f"unit '{unit}' but values above 1: " + ", ".join(f"{x:g}" for x in vals if x > 1), m,
                    c0["title"])
        else:   # a bare "rate" unit: proportions if every value is at most 1
            scale_of[m] = 100.0 if vals and max(vals) <= 1 else 1.0

    # ---------------------------------------------------------------- percentages printed with their fractions
    for i, om_ in enumerate(outcome_measures(study), start=1):
        if not SURV_TITLE.search(om_.get("title") or ""):
            continue
        texts = [om_.get("description") or "", om_.get("populationDescription") or ""]
        for cl in om_.get("classes", []):
            texts.append(cl.get("title") or "")
            for ca in cl.get("categories", []):
                texts.append(ca.get("title") or "")
                texts += [ms.get("comment") or "" for ms in ca.get("measurements", [])]
        seen = set()
        for txt in texts:
            for k_, rx in enumerate(FRACTION_PATTERNS):
                for mm in rx.finditer(txt):
                    if k_ == 0:
                        p_s, k, n = mm.group(1), int(mm.group(2)), int(mm.group(3))
                    else:
                        k, n, p_s = int(mm.group(1)), int(mm.group(2)), mm.group(3)
                    p = parse_num(p_s)
                    if n == 0 or k > n or p is None or (mm.group(0) in seen):
                        continue
                    seen.add(mm.group(0))
                    t = half_unit(p[1])
                    exact = 100.0 * k / n
                    if not (p[0] - t - 1e-9 <= exact <= p[0] + trunc * t + 1e-9):
                        flags.append(dict(nct=nct, rule="fraction", tier=TIER["fraction"],
                                          reason="percent_disagrees_with_fraction", measure=i,
                                          measure_title=om_.get("title") or "", cells=f"OM{i}|text|{mm.group(0)}",
                                          detail=f"{k}/{n} = {exact:.3f}% printed as {p_s}%"))

    # class-level denominators that change across the time points of one measure and group: the printed N is the
    # number followed at each time point, not the KM cohort
    changing = {}
    for c in rates:
        if c["N_class"] is not None and c["t_src"] == "class":
            changing.setdefault((c["measure"], c["group"]), set()).add(c["N_class"])
    changing = {k for k, v in changing.items() if len(v) > 1}

    km_cells = []
    for c in rates:
        m = c["measure"]
        if c["v"] is None or m in unit_bad or not km_ok_measure[m]:
            continue
        if event.search(c["cls"]) or event.search(c["cat"]):
            continue
        val, t = _pct(c["v"], scale_of[m])
        if not (0 <= val <= 100):
            continue
        c["pct"], c["tol"] = val, t
        c["lo_pct"] = _pct(c["lo"], scale_of[m]) if c["lo"] else None
        c["hi_pct"] = _pct(c["hi"], scale_of[m]) if c["hi"] else None
        c["subset"] = bool(subset.search(c["text"]) or subset.search(c["cls"]) or subset.search(c["cat"])
                           or (c["measure"], c["group"]) in changing)
        km_cells.append(c)

    # ---------------------------------------------------------------- range and exact support
    for c in km_cells:
        n = c["N"]
        if not n or c["subset"]:
            continue
        lo_w, hi_w = c["pct"] - c["tol"], c["pct"] + trunc * c["tol"]
        if lo_w <= 0 or hi_w >= 100:
            continue
        if window_outside_range(lo_w, hi_w, n):
            reason = "below_min_for_N" if hi_w < 100.0 / n else "above_max_for_N"
            add("range", reason, [c], f"{c['pct']:g}% outside [{100 / n:.2f}, {100 * (n - 1) / n:.2f}] for N={n}",
                c["measure"], c["title"])
        elif n <= PARAMS["grid_nmax"] and window_off_support(lo_w, hi_w, n):
            add("grid", "not_attainable_for_N", [c],
                f"{c['pct']:g}% not attainable for N={n}; nearest {nearest_attainable(c['pct'], n):.2f}%",
                c["measure"], c["title"])

    # ---------------------------------------------------------------- Greenwood floor
    for c in km_cells:
        n = c["N"]
        if not n or c["subset"] or not c["is_ci"] or c["ci_level"] is None or not c["lo_pct"] or not c["hi_pct"]:
            continue
        z = z_for(c["ci_level"])
        s_box = ((c["pct"] - c["tol"]) / 100, (c["pct"] + trunc * c["tol"]) / 100)
        lo = (c["lo_pct"][0] - c["lo_pct"][1]) / 100
        hi = (c["hi_pct"][0] + trunc * c["hi_pct"][1]) / 100
        if s_box[0] <= 0 or s_box[1] >= 1 or lo <= 0 or hi >= 1 or lo >= hi:
            continue
        if not (lo <= s_box[1] and s_box[0] <= hi):   # estimate outside its interval: the interval rule reports it
            continue
        se_max = max_se_from_interval(s_box, lo, hi, z)
        floor = greenwood_floor(s_box, n, z)
        if se_max < PARAMS["greenwood_factor"] * floor - 1e-12:
            add("greenwood", "interval_narrower_than_greenwood_floor", [c],
                f"widest compatible SE {100 * se_max:.3f} vs floor {100 * floor:.3f} percentage points for N={n} "
                f"({c['ci_level']:g}% interval)", c["measure"], c["title"])

    # ---------------------------------------------------------------- monotonicity within a measure
    landmark = _rx("landmark_text")
    series = {}
    for c in km_cells:
        if landmark.search(c["title"] + " " + c["text"]):
            continue    # landmark analyses: the time label names the landmark, and each landmark has its own cohort
        if c["t_days"] is not None and c["t_src"] in ("class", "category"):
            key = (c["measure"], c["group"], c["stratum"], label_residual(c["time_label"]))
            series.setdefault(key, []).append(c)
    for key, cs in series.items():
        cs = sorted(cs, key=lambda x: x["t_days"])
        done = False
        for a, b in itertools.combinations(cs, 2):
            if done:
                break
            if b["t_days"] > a["t_days"] and b["pct"] - b["tol"] > a["pct"] + trunc * a["tol"] + 1e-9:
                add("monotone", "rises_over_time", [a, b],
                    f"{a['pct']:g}% at {a['time_label']} then {b['pct']:g}% at {b['time_label']}", a["measure"],
                    a["title"])
                done = True

    # ---------------------------------------------------------------- estimate within its own interval
    def check_interval(c, v, lo, hi, kind):
        out = []
        tv = half_unit(v[1]) if v else 0
        if lo is not None and hi is not None and lo[0] - half_unit(lo[1]) > hi[0] + trunc * half_unit(hi[1]) + 1e-9:
            out.append("lower_above_upper")
        if v is not None and lo is not None and v[0] + trunc * tv < lo[0] - half_unit(lo[1]) - 1e-9:
            out.append("estimate_below_lower")
        if v is not None and hi is not None and v[0] - tv > hi[0] + trunc * half_unit(hi[1]) + 1e-9:
            out.append("estimate_above_upper")
        if out:
            add("interval", "+".join(out), [c], f"{kind}: {c.get('value_str', c.get('h_str'))} "
                f"({c.get('lo_str', c.get('l_str'))}, {c.get('hi_str', c.get('u_str'))})", c["measure"], c["title"])

    for c in rates + times:
        if c["v"] is not None and (c["lo"] is not None or c["hi"] is not None):
            check_interval(c, c["v"], c["lo"], c["hi"], c["kind"])
    for c in hrs:
        if c["h"] is not None and c["l"] is not None and c["u"] is not None:
            check_interval(dict(c, value_str=c["h_str"], lo_str=c["l_str"], hi_str=c["u_str"]), c["h"], c["l"],
                           c["u"], "hazard ratio")

    # ---------------------------------------------------------------- Cox information bound
    hr_excl = _rx("hr_exclude_method")
    for c in hrs:
        if c["h"] is None or c["l"] is None or c["u"] is None or re.search(r"(?i)\blog\b", c["hr_param"]):
            continue
        if c["sides"] not in ("TWO_SIDED", "") or c["level"] is None or c["n_groups"] < PARAMS["hr_min_groups"]:
            continue
        if not c["n_listed"] or hr_excl.search(c["method"] + " " + c["title"]):
            continue
        l = c["l"][0] - half_unit(c["l"][1])
        u = c["u"][0] + trunc * half_unit(c["u"][1])
        if l <= 0 or u <= l:
            continue
        hv = c["h"][0]
        if not (c["l"][0] - half_unit(c["l"][1]) <= hv + half_unit(c["h"][1]) and
                hv - half_unit(c["h"][1]) <= c["u"][0] + trunc * half_unit(c["u"][1])):
            continue   # estimate outside its interval: reported by the interval rule
        s_max, n_needed = hr_info_bound(l, u, c["n_listed"], z_for(c["level"]))
        documented = [int(next(g for g in mm.groups() if g)) for mm in
                      _rx("larger_population_text").finditer(c["method"] + " " + c["text"])]
        if any(x >= n_needed for x in documented):
            continue    # the record documents an analysis population large enough for the interval
        if _rx("other_population_text").search(c["method"]) and enrollment and enrollment >= n_needed:
            continue    # the analysis names another population than the listed groups, and enrollment allows it
        if c["n_listed"] < n_needed - 1e-9:
            add("hr_info", "interval_narrower_than_information_bound",
                [dict(c, value_str=c["h_str"], lo_str=c["l_str"], hi_str=c["u_str"], N=c["n_listed"],
                      group=c["groups"], cls=f"analysis {c['analysis']}", cat="")],
                f"{c['level']:g}% interval needs at least {math.ceil(n_needed)} events; {c['n_listed']} participants "
                f"in the compared groups ({c['n_measure_total']} in the measure)", c["measure"], c["title"])

    # ---------------------------------------------------------------- copies between outcomes or arms
    trip = {}
    for c in km_cells:
        if c["lo_pct"] and c["hi_pct"] and 0 < c["pct"] < 100 and c["t_days"] is not None:
            trip.setdefault((c["measure"], c["group"]), []).append(c)
    keys = sorted(trip)
    for k1, k2 in itertools.combinations(keys, 2):
        a_cells, b_cells = trip[k1], trip[k2]
        a0, b0 = a_cells[0], b_cells[0]
        if k1[0] != k2[0]:
            fa, fb = a0["endpoint"][0], b0["endpoint"][0]
            if a0["group_title"] != b0["group_title"] or fa == fb or "surv" in (fa, fb):
                continue
            reason = "cells_identical_across_endpoints"
        else:
            if a0["N"] is None or b0["N"] is None or a0["N"] == b0["N"]:
                continue
            reason = "cells_identical_across_arms"
        same = [(x, y) for x in a_cells for y in b_cells if x["t_days"] == y["t_days"] and
                abs(x["pct"] - y["pct"]) < 1e-9 and abs(x["lo_pct"][0] - y["lo_pct"][0]) < 1e-9 and
                abs(x["hi_pct"][0] - y["hi_pct"][0]) < 1e-9]
        events = max((x["N"] or 0) * (1 - x["pct"] / 100) for x, _ in same) if same else 0
        if len(same) >= PARAMS["copy_min_cells"] and events >= PARAMS["copy_min_events"]:
            add("copy", reason, [z for p in same[:2] for z in p],
                f"{len(same)} cells with identical estimate and limits", k1[0], a0["title"])

    # ---------------------------------------------------------------- secondary: monotonicity across measures
    acr = {}
    for c in km_cells:
        if c["t_src"] == "title" and c["N"] and c["t_days"] is not None:
            acr.setdefault((c["endpoint"], c["group_title"], c["N"], c["stratum"]), []).append(c)
    for key, cs in acr.items():
        if len({c["measure"] for c in cs}) < 2:
            continue
        cs = sorted(cs, key=lambda x: x["t_days"])
        for a, b in itertools.combinations(cs, 2):
            if b["measure"] != a["measure"] and b["t_days"] > a["t_days"] and \
                    b["pct"] - b["tol"] > a["pct"] + trunc * a["tol"] + 1e-9:
                add("monotone_across", "rises_across_measures", [a, b],
                    f"OM{a['measure']} {a['pct']:g}% then OM{b['measure']} {b['pct']:g}% at a later time",
                    b["measure"], b["title"])
                break

    # ---------------------------------------------------------------- secondary: median versus landmark
    nr = _rx("nr_text")
    tt = PARAMS["secondary_time_tol"]
    medians = [m for m in times if ((m["param_type"] or "").upper() == "MEDIAN" or re.search(r"(?i)median",
                                                                                            m["title"]))]
    for m in medians:
        upd = time_unit_days(m["unit"])
        if upd is None or not m["N"] or excl.search(m["title"] + " " + m["text"]):
            continue
        is_nr = m["v"] is None and bool(nr.search(" ".join(str(x) for x in (m["comment"], m["value_str"],
                                                                            m["lo_str"], m["hi_str"]) if x)))
        m_lab = norm_title(m["cls"]) + norm_title(m["cat"])
        for r in km_cells:
            if r["endpoint"][0] != m["endpoint"][0] or r["group_title"] != m["group_title"] or r["N"] != m["N"]:
                continue
            if r["t_days"] is None:
                continue
            r_lab = r["stratum"].replace("|", "")
            if r_lab != m_lab or _res(r["time_label"]) not in ("", _res(m_lab)):
                continue
            t = r["t_days"]
            if is_nr:
                if r["pct"] + trunc * r["tol"] < 50:
                    add("median_landmark", "median_not_reached_rate_below_50", [m, r],
                        f"median not reached (OM{m['measure']}) but {r['pct']:g}% at {t:g} days", r["measure"],
                        r["title"])
                    break
                continue
            if m["v"] is None:
                continue
            mlo = (m["v"][0] - half_unit(m["v"][1])) * upd
            mhi = (m["v"][0] + trunc * half_unit(m["v"][1])) * upd
            if mhi < t * (1 - tt) and r["pct"] - r["tol"] > 50:
                add("median_landmark", "median_before_landmark_rate_above_50", [m, r],
                    f"median {m['value_str']} {m['unit']} (OM{m['measure']}) before {t:g} days but {r['pct']:g}%",
                    r["measure"], r["title"])
                break
            if mlo > t * (1 + tt) and r["pct"] + trunc * r["tol"] < 50:
                add("median_landmark", "median_after_landmark_rate_below_50", [m, r],
                    f"median {m['value_str']} {m['unit']} (OM{m['measure']}) after {t:g} days but {r['pct']:g}%",
                    r["measure"], r["title"])
                break

    # ---------------------------------------------------------------- secondary: PFS above OS
    def same_arm(a, b):
        return (a["group_title"] == b["group_title"] and a["N"] and a["N"] == b["N"] and
                norm_title(a["cls"]) + norm_title(a["cat"]) == norm_title(b["cls"]) + norm_title(b["cat"]))

    pm = [m for m in medians if m["endpoint"][0] == "pfs" and m["v"] is not None and time_unit_days(m["unit"])]
    om = [m for m in medians if m["endpoint"][0] == "os" and m["v"] is not None and time_unit_days(m["unit"])]
    for a, b in itertools.product(pm, om):
        if not same_arm(a, b):
            continue
        a_lo = (a["v"][0] - half_unit(a["v"][1])) * time_unit_days(a["unit"])
        b_hi = (b["v"][0] + trunc * half_unit(b["v"][1])) * time_unit_days(b["unit"])
        if a_lo > b_hi * (1 + tt):
            add("pfs_above_os", "pfs_median_above_os_median", [a, b],
                f"median PFS {a['value_str']} {a['unit']} above median OS {b['value_str']} {b['unit']}",
                a["measure"], a["title"])
            break
    pr = [c for c in km_cells if c["endpoint"][0] == "pfs" and c["t_days"] is not None]
    orr = [c for c in km_cells if c["endpoint"][0] == "os" and c["t_days"] is not None]
    for a, b in itertools.product(pr, orr):
        if _res(a["time_label"]) or _res(b["time_label"]) or a["stratum"] != b["stratum"]:
            continue
        if a["t_days"] == b["t_days"] and a["group_title"] == b["group_title"] and a["N"] and a["N"] == b["N"] \
                and a["pct"] - a["tol"] > b["pct"] + trunc * b["tol"] + 1e-9:
            add("pfs_above_os", "pfs_rate_above_os_rate", [a, b], f"PFS {a['pct']:g}% above OS {b['pct']:g}% at "
                f"{a['t_days']:g} days", a["measure"], a["title"])
            break

    info = dict(screenable=int(screenable(rates, times, hrs)), n_rate_cells=sum(c["v"] is not None for c in rates),
                n_km_cells=len(km_cells), n_km_cells_with_N=sum(1 for c in km_cells if c["N"]),
                n_time_cells=sum(c["v"] is not None for c in times),
                n_hr=sum(c["h"] is not None and c["l"] is not None and c["u"] is not None for c in hrs),
                min_km_N=min((c["N"] for c in km_cells if c["N"]), default=""))
    return flags, info
