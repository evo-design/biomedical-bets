"""Shared definitions for counts-as-percentages: paths, number parsing and the count-signature rule.

The rule: an outcome measure posted under a percentage-of-participants unit is flagged when it has a block
of at least two categories and, in every arm that can be evaluated, the values are integers that sum exactly to the
arm's number analyzed (N), with N not 100 and the sum more than 2 away from 100.
"""
import collections
import gzip
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "counts-as-percentages"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIG = A / "figures"
D = DATA / SLUG
RAW = D / "raw_ctgov"              # every study with posted results, API v2, 1,000 per page (gzipped JSON)
RAW_COND = D / "raw_ctgov_conditions"  # the same studies, condition MeSH terms only
DOCS = D / "docs"                  # the PRESERVE 1 record, its analysis plan, the paper and its supplement
RECS = D / "records"               # full records of the flagged and sampled studies (read by a language model)

NCT_INDEX = "NCT04607668"          # PRESERVE 1

# ---------------------------------------------------------------------------------------------- unit classes
PCT = re.compile(r"percent|%|pct")
PEOPLE = re.compile(r"participant|patient|subject|people|person|individual|responder|women|men|child|infant|adult|"
                    r"volunteer|case|eye|lesion|mother|neonate|baby|boy|girl|student|resident|household|caregiver")
# word-boundary variant (sensitivity analysis): "men" no longer matches inside "treatment"
PEOPLE_WB = re.compile(r"\b(participants?|patients?|subjects?|people|persons?|individuals?|responders?|women|men|"
                       r"child(ren)?|infants?|adults?|volunteers?|cases?|eyes?|lesions?|mothers?|neonates?|bab(y|ies)|"
                       r"boys?|girls?|students?|residents?|households?|caregivers?)\b")
EXCL = re.compile(r"change|point|predicted|time|weight|body|reduction|increase|decrease|improvement from")
BOR = re.compile(r"best (overall )?response|overall response|tumou?r response|\bbor\b|recist")
DIV100 = {1, 2, 4, 5, 10, 20, 25, 50}
DECOYS = [-3, -2, -1, 1, 2, 3]
EPS = 1e-9


def unit_class(u):
    """(P, Pany, P_wordboundary) for a unit string."""
    u = (u or "").lower()
    pany = bool(PCT.search(u))
    p = pany and bool(PEOPLE.search(u)) and not EXCL.search(u)
    pwb = pany and bool(PEOPLE_WB.search(u)) and not EXCL.search(u)
    return p, pany, pwb


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def pick_denom(denoms):
    """denoms: list of {units, counts:[{groupId,value}]} -> {groupId: N}; the 'participants' entry if present."""
    if not denoms:
        return {}
    d = next((x for x in denoms if (x.get("units") or "").strip().lower() == "participants"), denoms[0])
    return {c["groupId"]: num(c.get("value")) for c in d.get("counts", [])}


def blocks_of(o):
    """Category blocks of one outcome measure.

    (a) each class with at least two categories is a block, with the class's own denominators if it has them;
    (b) all classes that have exactly one category form one block together (class titles act as categories), with
        class denominators only if they agree for an arm, else the measure-level denominator.
    """
    classes = o.get("classes") or []
    mden = pick_denom(o.get("denoms"))
    singles = []
    for cl in classes:
        cats = cl.get("categories") or []
        if len(cats) >= 2:
            cden = pick_denom(cl.get("denoms")) if cl.get("denoms") else {}
            N = cden if cden else mden
            gids = set()
            labels = []
            for c in cats:
                labels.append((cl.get("title") or "") + " | " + (c.get("title") or ""))
                for m in c.get("measurements") or []:
                    gids.add(m["groupId"])
            vals = collections.defaultdict(list)
            for c in cats:
                mm = {m["groupId"]: m.get("value") for m in c.get("measurements") or []}
                for g in sorted(gids):
                    vals[g].append(mm.get(g))
            yield dict(kind="a", labels=labels, vals=dict(vals), N=N)
        elif len(cats) == 1:
            singles.append(cl)
    if len(singles) >= 2:
        gids = set()
        labels = []
        for cl in singles:
            labels.append((cl.get("title") or "") + " | " + (cl["categories"][0].get("title") or ""))
            for m in cl["categories"][0].get("measurements") or []:
                gids.add(m["groupId"])
        cdens = [pick_denom(cl.get("denoms")) if cl.get("denoms") else None for cl in singles]
        N = {}
        for g in sorted(gids):
            cv = [cd.get(g) if cd else None for cd in cdens]
            if all(cd is not None for cd in cdens) and len(set(cv)) == 1 and cv[0] is not None:
                N[g] = cv[0]
            else:
                N[g] = mden.get(g)
        vals = {g: [] for g in sorted(gids)}
        for cl in singles:
            mm = {m["groupId"]: m.get("value") for m in cl["categories"][0].get("measurements") or []}
            for g in sorted(gids):
                vals[g].append(mm.get(g))
        yield dict(kind="b", labels=labels, vals=vals, N=N)


def evaluate(block, offset=0):
    """Apply the count-signature rule to one block (offset shifts every arm's N, for the decoy null)."""
    arms = []
    for g in sorted(block["vals"]):
        vs = block["vals"][g]
        N = block["N"].get(g)
        if N is None:
            continue
        N = N + offset
        if N <= 0:
            continue
        fv = [num(v) for v in vs]
        if any(v is None for v in fv):
            continue
        s = sum(fv)
        isint = all(abs(v - round(v)) < EPS for v in fv)
        sumN = abs(s - N) < EPS
        passes = isint and sumN and abs(N - 100) > EPS and abs(s - 100) > 2
        arms.append(dict(g=g, vals=fv, N=N, sum=s, isint=isint, sumN=sumN, passes=passes, near100=abs(s - 100) <= 2))
    ev = len(arms) > 0
    return dict(arms=arms, evaluable=ev,
                strict=ev and all(a["passes"] for a in arms),
                lenient=any(a["passes"] for a in arms),
                all_sumN=ev and all(a["sumN"] for a in arms),
                all_100=ev and all(a["near100"] for a in arms))


def fmt_vals(v):
    return "/".join(str(int(round(x))) if abs(x - round(x)) < EPS else repr(x) for x in v)


def iter_pages(raw_dir):
    pages = sorted(p for p in Path(raw_dir).iterdir() if p.name.startswith("page_") and p.name.endswith(".json.gz"))
    if not pages:
        raise SystemExit(f"no cached pages in {raw_dir}; run fetch_data.sh")
    for p in pages:
        with gzip.open(p) as f:
            yield p.name, json.load(f)


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (c - h, c + h)
