"""Shared definitions for the impossible-survival-numbers pipeline: paths, snapshot access, frame rules, number
parsing, Kaplan-Meier (KM) and Cox arithmetic, and extraction of survival cells from ClinicalTrials.gov results.

Every printed value is read as its string. Its rounding tolerance is half a unit of its last printed decimal.
"""
import gzip
import json
import math
import re
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "impossible-survival-numbers"
A = REPO / "analysis" / SLUG
RES = A / "results"
D = DATA / SLUG
REGISTRY = D / "registry"
FRAMES = D / "frames"
EPS = 1e-9


# ----------------------------------------------------------------------------------------------- snapshot access
def snapshot_dir():
    """The single registry snapshot under DATA/<slug>/registry/ (the step stops if there are none or several)."""
    snaps = sorted(p for p in REGISTRY.glob("*") if (p / "manifest.json").exists())
    if len(snaps) != 1:
        raise SystemExit(f"expected exactly one finished snapshot in {REGISTRY}, found {len(snaps)}")
    return snaps[0]


def iter_snapshot(snap):
    man = json.load(open(snap / "manifest.json"))
    for row in man["pages"]:
        with gzip.open(snap / "pages" / row["file"], "rb") as f:
            j = json.loads(f.read())
        if len(j["studies"]) != row["studies"]:
            raise SystemExit(f"{row['file']}: {len(j['studies'])} studies, manifest says {row['studies']}")
        yield from j["studies"]


def iter_frame(name):
    """Records of one frame, as written by 02_frames.py."""
    with gzip.open(FRAMES / f"{name}.jsonl.gz", "rt") as f:
        for line in f:
            yield json.loads(line)


def nct_of(study):
    return study["protocolSection"]["identificationModule"]["nctId"]


# ----------------------------------------------------------------------------------------------- frame rules
NEOPLASMS = "D009369"   # MeSH Neoplasms; the frame uses the record's condition terms and their MeSH ancestors
SURV_TITLE = re.compile(
    r"(?i)surviv|\b(progression|event|disease|relapse|recurrence|failure|metastas[ie]s|metastatic|leuka?emia)"
    r"[- ]?free\b|free (of|from) (disease[- ])?(progression|relapse|recurrence)|\b(os|pfs|efs|dfs|rfs|mfs|lfs|ffs)\b")


def is_neoplasm(study):
    cb = study.get("derivedSection", {}).get("conditionBrowseModule", {})
    ids = {m.get("id") for m in cb.get("meshes", [])} | {m.get("id") for m in cb.get("ancestors", [])}
    return NEOPLASMS in ids


def outcome_measures(study):
    return study.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", []) or []


def survival_measure_indices(study):
    """One-based indices of posted outcome measures whose title names a survival-type endpoint."""
    return [i for i, om in enumerate(outcome_measures(study), start=1) if SURV_TITLE.search(om.get("title") or "")]


# ----------------------------------------------------------------------------------------------- number parsing
_NUM = re.compile(r"^\s*([-+]?\d+(?:\.\d+)?)\s*$")


def parse_num(s):
    """(value, decimals) for a printed number, or None. Values with |v| >= 9999 are registry placeholders."""
    if s is None:
        return None
    t = str(s).strip().replace(",", "")
    m = _NUM.match(t)
    if not m:
        return None
    txt = m.group(1)
    v = float(txt)
    if abs(v) >= 9999:
        return None
    return v, (len(txt.split(".")[1]) if "." in txt else 0)


def half_unit(dec):
    return 0.5 * 10 ** (-dec)


def z_for(level_pct, sides=2):
    return float(norm.ppf(1 - (1 - level_pct / 100.0) / sides))


# ----------------------------------------------------------------------------------------------- KM arithmetic
@lru_cache(maxsize=None)
def km_support(n):
    """Sorted array of every attainable KM value strictly above 0 for a cohort of n (1 included).

    An event with r at risk multiplies survival by (r-1)/r; tied events telescope to the same product; a censoring
    removes one person without a factor. The attainable positive values are therefore the products of (r-1)/r over
    the subsets of {2, ..., n}, and the support for n is the support for n-1 together with it times (n-1)/n.
    """
    if n < 1:
        raise ValueError(n)
    vals = np.array([1.0])
    for r in range(2, n + 1):
        cand = np.sort(np.concatenate([vals, vals * ((r - 1) / r)]))
        keep = np.concatenate([[True], np.diff(cand) > 1e-13])   # merge float copies of one rational
        vals = cand[keep]
    return vals


def window_outside_range(lo, hi, n):
    """True if the window [lo, hi] (percent, strictly inside (0, 100)) misses [100/n, 100(n-1)/n]."""
    return hi < 100.0 / n - EPS or lo > 100.0 * (n - 1) / n + EPS


def window_off_support(lo, hi, n):
    """True if no attainable KM value for n (percent) lies in the window [lo, hi]."""
    g = km_support(n) * 100.0
    i = np.searchsorted(g, lo - EPS)
    return not (i < len(g) and g[i] <= hi + EPS)


def nearest_attainable(v, n):
    g = km_support(n) * 100.0
    return float(g[int(np.argmin(np.abs(g - v)))])


# Interval transformations used for KM confidence intervals (R survival and SAS PROC LIFETEST offer these five).
def _g(kind, s):
    if kind == "plain":
        return s
    if kind == "log":
        return math.log(s)
    if kind == "loglog":
        return math.log(-math.log(s))
    if kind == "logit":
        return math.log(s / (1 - s))
    if kind == "asin":
        return math.asin(math.sqrt(s))
    raise ValueError(kind)


def _gprime_abs(kind, s):
    if kind == "plain":
        return 1.0
    if kind == "log":
        return 1.0 / s
    if kind == "loglog":
        return 1.0 / (s * abs(math.log(s)))
    if kind == "logit":
        return 1.0 / (s * (1 - s))
    if kind == "asin":
        return 1.0 / (2 * math.sqrt(s * (1 - s)))
    raise ValueError(kind)


KM_CI_KINDS = ("plain", "log", "loglog", "logit", "asin")


def max_se_from_interval(s_box, lo, hi, z):
    """Largest standard error of S (fractions) compatible with a printed interval [lo, hi] under any of the five
    transformations, with S anywhere in its rounding box s_box = (s_min, s_max). All arguments are fractions
    strictly inside (0, 1); lo and hi are already widened by their rounding tolerance."""
    best = 0.0
    grid = np.linspace(s_box[0], s_box[1], 9)
    for kind in KM_CI_KINDS:
        width = abs(_g(kind, hi) - _g(kind, lo))
        for s in grid:
            if 0 < s < 1:
                best = max(best, width / (2 * z) / _gprime_abs(kind, s))
    return best


def greenwood_floor(s_box, n, z):
    """Smallest Greenwood standard error of a KM estimate S from a cohort of n, over S in its rounding box.

    With r_j at risk and d_j events at the j-th event time, Greenwood's sum is sum d_j / (r_j (r_j - d_j)) =
    sum (1/(r_j - d_j) - 1/r_j). Censoring only lowers later r_j, and r_1 <= n, so the sum is at least
    (1/n)(1/S - 1), with equality without censoring; hence Var(S) >= S(1 - S)/n. The floor here uses n + z^2 in
    place of n, which also admits Wilson score intervals for crude proportions (their half-width over z is at least
    sqrt(S(1 - S)/(n + z^2)))."""
    s_lo, s_hi = s_box
    cands = [s_lo, s_hi] + ([0.5] if s_lo < 0.5 < s_hi else [])
    return min(math.sqrt(s * (1 - s) / (n + z * z)) for s in cands if 0 < s < 1)


def hr_info_bound(l, u, n_total, z):
    """Cox information bound. l and u are the printed limits widened by rounding. Any unweighted Cox model
    (stratified or not, Breslow or Efron ties) has information at most D/4 for D events at every coefficient, and
    D <= n_total, so SE(log HR) >= 2/sqrt(n_total). Returns (s_max, n_needed): the largest log SE compatible with
    the limits and the smallest number of events that allows it."""
    s_max = math.log(u / l) / (2 * z)
    return s_max, (4.0 / s_max ** 2 if s_max > 0 else float("inf"))


# ----------------------------------------------------------------------------------------------- text parsing
UNIT_DAYS = {"day": 1.0, "week": 7.0, "month": 30.4375, "year": 365.25}
WORDNUM = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6, "seven": 7, "eight": 8, "nine": 9,
           "ten": 10, "twelve": 12, "eighteen": 18, "twenty-four": 24, "thirty-six": 36, "half": 0.5}
_U = r"(days?|d|weeks?|wks?|wk|months?|mos?|mths?|mo|years?|yrs?|yr|y)"
_T1 = re.compile(r"(?i)(?<![\w.])(\d+(?:\.\d+)?|" + "|".join(WORDNUM) + r")\s*[- ]?\s*" + _U + r"(?![a-z])")
_T2 = re.compile(r"(?i)\b(day|week|month|year)s?\s*[-#: ]?\s*(\d+(?:\.\d+)?)(?![\d.])")


def _unit_key(u):
    u = u.lower()
    return "day" if u.startswith("d") else "week" if u.startswith("w") else "month" if u.startswith("m") else "year"


def parse_time_days(text):
    """The single time point (days) named in a label, or None if there is none or more than one."""
    if not text:
        return None
    found = set()
    for m in _T1.finditer(text):
        num = m.group(1).lower()
        val = WORDNUM[num] if num in WORDNUM else float(num)
        found.add(round(val * UNIT_DAYS[_unit_key(m.group(2))], 3))
    for m in _T2.finditer(text):
        found.add(round(float(m.group(2)) * UNIT_DAYS[_unit_key(m.group(1))], 3))
    return found.pop() if len(found) == 1 else None


def time_unit_days(unit):
    u = (unit or "").lower()
    for k in ("day", "week", "month", "year"):
        if k in u:
            return UNIT_DAYS[k]
    return None


FAMILIES = [
    ("pfs", r"progression[- ]?free|free (of|from) (disease[- ])?progression|\bpfs\b"),
    ("efs", r"event[- ]?free|\befs\b"), ("dfs", r"disease[- ]?free|\bdfs\b"),
    ("rfs", r"relapse[- ]?free|recurrence[- ]?free|\brfs\b"), ("mfs", r"metasta\w*[- ]?free|\bmfs\b"),
    ("lfs", r"leuka?emia[- ]?free|\blfs\b"), ("ffs", r"failure[- ]?free|\bffs\b"), ("gfs", r"gvhd|graft"),
    ("css", r"disease[- ]?specific|cancer[- ]?specific|cause[- ]?specific"), ("os", r"overall surviv|\bos\b"),
]
_STOP = re.compile(r"(?i)\b(rate|rates|percentage|percent|probability|proportion|median|estimated|estimate|kaplan|"
                   r"meier|km|participants|patients|of|at|the|with|in|by|time|to|and|a|an|landmark|point|surviving)\b")


def endpoint_key(title):
    """(family, remainder): the endpoint family named by a measure title and the words left after removing the
    family, time expressions and generic words."""
    t = (title or "").lower()
    fam = "surv"
    for name, rx in FAMILIES:
        if re.search(rx, t):
            fam = name
            break
    rest = re.sub(r"\([^)]*\)", " ", t)
    rest = _T1.sub(" ", rest)
    rest = _T2.sub(" ", rest)
    rest = re.sub(r"surviv\w*", " ", rest)
    rest = re.sub(r"\b(overall|progression|event|disease|relapse|recurrence|metastas[ie]s|leuka?emia|failure|free|"
                  r"specific|cancer|cause|os|pfs|efs|dfs|rfs|gvhd|graft)\b", " ", rest)
    rest = _STOP.sub(" ", rest)
    return fam, re.sub(r"[^a-z]+", " ", rest).strip()


_LABEL_STOP = re.compile(r"(?i)\b(at|after|from|since|of|the|by|within|post|month|months|year|years|week|weeks|day|days|"
                         r"rate|rates|survival|landmark|time|point|timepoint|estimate|estimated|"
                         r"probability|percentage|percent|follow|up|randomi[sz]ation|treatment|start|baseline|"
                         r"enrollment|enrolment|registration|transplant|transplantation|study|entry)\b")


def label_residual(text):
    """What a class or category label says besides its time point (counts such as "n=45", time expressions, generic
    words, and non-letters removed; other parenthetical text kept). Cells are compared over time only if their
    residuals match."""
    t = re.sub(r"(?i)\bn\s*=\s*\d+", " ", text or "")
    t = _T1.sub(" ", t)
    t = _T2.sub(" ", t)
    t = _LABEL_STOP.sub(" ", t)
    return re.sub(r"[^a-z]+", " ", t.lower()).strip()


def norm_title(s):
    return re.sub(r"\s+", " ", (s or "").strip().lower())


PCT_UNIT = re.compile(r"(?i)percent|%")
FRAC_UNIT = re.compile(r"(?i)proportion|probabilit|fraction")
RATE_WORD = re.compile(r"(?i)\brate\b")
NOT_RATE_UNIT = re.compile(r"(?i)\bper\b|person|patient[- ]?(years?|months?)|/\s*\d|ratio\b|change|score")


def _denoms(block):
    """groupId -> N from a denominator list whose units count people."""
    if not block:
        return {}
    pick = next((d for d in block if re.search(r"(?i)participant|patient|subject|people|person",
                                               d.get("units") or "")), None)
    if pick is None:
        return {}
    out = {}
    for c in pick.get("counts", []):
        p = parse_num(c.get("value"))
        if p is not None and p[1] == 0 and p[0] > 0:
            out[c["groupId"]] = int(p[0])
    return out


def measure_kind(om):
    """'rate' for cells whose unit is a percentage, proportion or probability (whatever the parameter type), 'time'
    for cells in a time unit, otherwise None."""
    unit = om.get("unitOfMeasure") or ""
    pt = (om.get("paramType") or "").upper()
    if pt in ("COUNT_OF_PARTICIPANTS", "COUNT_OF_UNITS") or NOT_RATE_UNIT.search(unit):
        return None
    if PCT_UNIT.search(unit) or FRAC_UNIT.search(unit):
        return "rate"
    if time_unit_days(unit) is not None:
        return "time"
    if RATE_WORD.search(unit):
        return "rate"
    return None


INTERVAL_DISP = re.compile(r"(?i)confidence interval|full range|inter-?quartile range")


def ci_level(disp):
    m = re.search(r"(\d+(?:\.\d+)?)\s*%\s*confidence", disp or "", re.I)
    return float(m.group(1)) if m else None


def unpad(*nums):
    """Printed numbers of one cell whose decimals are all zero (for example 53.0 (7.0, 86.0)) are read as integers
    padded with zeros, so their tolerance is that of an integer. Cells with any nonzero decimal keep their
    precision."""
    present = [x for x in nums if x is not None]
    if present and all(x[1] > 0 and x[0] == round(x[0]) for x in present):
        return tuple(None if x is None else (x[0], 0) for x in nums)
    return nums


def extract_cells(study, measure_filter=None):
    """Cells of the survival-type measures of a record: (rates, times, hrs), lists of dicts."""
    nct = nct_of(study)
    rates, times, hrs = [], [], []
    for i, om in enumerate(outcome_measures(study), start=1):
        title = om.get("title") or ""
        if not SURV_TITLE.search(title):
            continue
        if measure_filter is not None and i not in measure_filter:
            continue
        kind = measure_kind(om)
        gtitle = {g["id"]: norm_title(g.get("title")) for g in om.get("groups", [])}
        mden = _denoms(om.get("denoms"))
        unit = om.get("unitOfMeasure") or ""
        disp = om.get("dispersionType") or ""
        has_interval = bool(INTERVAL_DISP.search(disp))
        level = ci_level(disp)
        text = " ".join([om.get("description") or "", om.get("populationDescription") or ""])
        base = dict(nct=nct, measure=i, title=title, unit=unit, param_type=om.get("paramType") or "",
                    disp=disp, ci_level=level, is_ci="confidence interval" in disp.lower(), text=text,
                    time_frame=om.get("timeFrame") or "", endpoint=endpoint_key(title),
                    measure_type=om.get("type") or "")
        if kind in ("rate", "time"):
            all_vals, all_lims = [], []
            for cl in om.get("classes", []):
                for ca in cl.get("categories", []):
                    for ms in ca.get("measurements", []):
                        p = parse_num(ms.get("value"))
                        if p is not None:
                            all_vals.append(p[0])
                        if has_interval:
                            for key in ("lowerLimit", "upperLimit"):
                                q = parse_num(ms.get(key))
                                if q is not None:
                                    all_lims.append(q[0])
            mtime = parse_time_days(title)
            for ci_, cl in enumerate(om.get("classes", [])):
                cden = _denoms(cl.get("denoms"))
                ctit = cl.get("title") or ""
                for ki, ca in enumerate(cl.get("categories", [])):
                    ktit = ca.get("title") or ""
                    t_cl, t_ca = parse_time_days(ctit), parse_time_days(ktit)
                    if t_cl is not None and t_ca is None:
                        t, label, tsrc = t_cl, ctit, "class"
                    elif t_ca is not None and t_cl is None:
                        t, label, tsrc = t_ca, ktit, "category"
                    elif t_cl is None and t_ca is None:
                        t, label, tsrc = mtime, "", "title"
                    else:
                        t, label, tsrc = None, "", "ambiguous"
                    other = ktit if tsrc == "class" else ctit if tsrc == "category" else ctit + "|" + ktit
                    for ms in ca.get("measurements", []):
                        g = ms.get("groupId")
                        v, lo, hi = unpad(parse_num(ms.get("value")),
                                          parse_num(ms.get("lowerLimit")) if has_interval else None,
                                          parse_num(ms.get("upperLimit")) if has_interval else None)
                        row = dict(base, kind=kind, group=g, group_title=gtitle.get(g, ""), cls=ctit, cat=ktit,
                                   class_idx=ci_, cat_idx=ki, t_days=t, t_src=tsrc, time_label=label,
                                   stratum=norm_title(other), N=cden.get(g, mden.get(g)),
                                   N_class=cden.get(g), N_measure=mden.get(g), value_str=ms.get("value"),
                                   lo_str=ms.get("lowerLimit") if has_interval else None,
                                   hi_str=ms.get("upperLimit") if has_interval else None,
                                   comment=ms.get("comment") or "", unit_values=tuple(all_vals),
                                   unit_limits=tuple(all_lims), v=v, lo=lo, hi=hi)
                        (rates if kind == "rate" else times).append(row)
        for ai, an in enumerate(om.get("analyses", []) or [], start=1):
            pt = an.get("paramType") or ""
            if not re.search(r"(?i)hazard", pt):
                continue
            gids = an.get("groupIds") or []
            ns = [mden.get(g) for g in gids]
            hrs.append(dict(base, analysis=ai, hr_param=pt, groups=",".join(gids), n_groups=len(gids),
                            group_titles=" | ".join(gtitle.get(g, "") for g in gids),
                            n_listed=(sum(ns) if ns and all(x is not None for x in ns) else None),
                            n_measure_total=(sum(mden.values()) if mden else None),
                            **dict(zip(("h", "l", "u"), unpad(parse_num(an.get("paramValue")),
                                                               parse_num(an.get("ciLowerLimit")),
                                                               parse_num(an.get("ciUpperLimit"))))),
                            h_str=an.get("paramValue"),
                            l_str=an.get("ciLowerLimit"), u_str=an.get("ciUpperLimit"),
                            level=(parse_num(an.get("ciPctValue")) or (None,))[0], sides=an.get("ciNumSides") or "",
                            method=" ".join(filter(None, [an.get("statisticalMethod"), an.get("statisticalComment"),
                                                          an.get("estimateComment"), an.get("groupDescription"),
                                                          an.get("ciLowerLimitComment"),
                                                          an.get("ciUpperLimitComment")]))))
    return rates, times, hrs


def screenable(rates, times, hrs):
    """A record can be screened if it has a rate cell with N, a time cell with an interval, or an HR with limits."""
    return (any(c["v"] is not None and c["N"] for c in rates)
            or any(c["v"] is not None and (c["lo"] is not None or c["hi"] is not None) for c in times)
            or any(c["h"] is not None and c["l"] is not None and c["u"] is not None for c in hrs))
