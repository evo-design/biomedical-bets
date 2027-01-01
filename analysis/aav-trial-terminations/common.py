"""Shared paths, text rules and statistics for the aav-trial-terminations analysis.

The text rules (AAV detection, ocular call, route call, follow-up flag) are described in README.md (Definitions).
"""
import gzip
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact, norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "aav-trial-terminations"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIG = A / "figures"
D = DATA / SLUG
CTGOV = D / "ctgov"
SITE_FIG = REPO / "site" / "assets" / "figures" / SLUG
SEED = 20261224

# --------------------------------------------------------------------------------------------------------------
# Record access
# --------------------------------------------------------------------------------------------------------------
QUERY_NAMES = ("q1_adeno_associated", "q2_aav_tokens", "q3_gene_therapy", "q4_genetic")


def iter_records():
    """Yield each study record once (first occurrence across the cached queries, in query and page order)."""
    seen = set()
    for q in QUERY_NAMES:
        pages = sorted((CTGOV / q).glob("page_*.json.gz"))
        if not pages:
            raise FileNotFoundError(f"no cached pages for {q} under {CTGOV}; run fetch_data.sh")
        for p in pages:
            with gzip.open(p, "rt", encoding="utf-8") as fh:
                for s in json.load(fh):
                    nct = s["protocolSection"]["identificationModule"]["nctId"]
                    if nct in seen:
                        continue
                    seen.add(nct)
                    yield q, s


def manifests():
    out = {}
    for q in QUERY_NAMES:
        out[q] = json.loads((CTGOV / q / "manifest.json").read_text())
    return out


# --------------------------------------------------------------------------------------------------------------
# Text rules
# --------------------------------------------------------------------------------------------------------------
# AAV vector evidence: "adeno-associated", any token starting with AAV, rAAV, scAAV or ssAAV (e.g. AAV2, AAVrh74,
# AAVCAGsCD59), Anc80, or the INN stem "-parvovec" used for AAV vector products. Every selected record that enters
# an analysis is checked in the record review (review_records.tsv; see README).
AAV_RE = re.compile(r"adeno[- ]?associated|\b(?:r|sc|ss)?AAV|parvovec|\bAnc80", re.I)
# "AAV" also abbreviates ANCA-associated vasculitis; such records are dropped unless they also name an AAV vector
# in words ("adeno-associated" or "parvovec").
VASC_RE = re.compile(r"vasculitis|\bANCA\b|granulomatosis with polyangiitis|microscopic polyangiitis|polyangiitis", re.I)
AAV_WORDS_RE = re.compile(r"adeno[- ]?associated|parvovec", re.I)

EYE_RE = re.compile(
    r"retin|macula|choroider|\bleber|achromatops|retinoschis|stargardt|glaucoma|uveitis|\beyes?\b|ocular|"
    r"optic (?:nerve|neuropath|atrophy)|\bLHON\b|amaurosis|blindness|vision loss|diabetic macular|geographic atrophy|"
    r"\bn?AMD\b|age[- ]related macular|cone[- ]rod|rod[- ]cone|\busher|bietti|monochromacy|cornea|albinism|"
    r"ophthalm|\bCNGA3|\bCNGB3|\bRPGR|\bRPE65|\bRS1\b|\bXLRP|\bXLRS|\bMERTK|\bPDE6", re.I)
EYE_ROUTE_RE = re.compile(r"subretinal|intravitreal|suprachoroidal|intracameral|intraocular", re.I)

ROUTE_PATTERNS = {
    "local_cns": re.compile(
        r"intracerebral|intraputamin|intrastriatal|intraparenchymal|putamen|striat|thalam|intrathecal|intracisternal|"
        r"cisterna magna|intracerebroventricular|\bICV\b|subpial|intra-?cisterna|lumbar puncture|stereotactic|"
        r"neurosurg|substantia nigra|intra-?hippocampal|basal forebrain|nucleus basalis|bilateral infusion", re.I),
    "intramuscular": re.compile(r"intramuscular|\bIM\b injection|isolated limb|limb perfusion|intra-?muscular", re.I),
    "other_local": re.compile(
        r"intracoronary|intramyocard|endocardial|transendocardial|intra-?articular|intracochlear|cochlea|round window|"
        r"intradermal|intrapleural|intranasal|inhal|aerosol|bronchoscop|nebuli|salivary|parotid|intratumoral|"
        r"intraprostatic|intrapericardial|subcutaneous|intra-?arterial|intradiscal", re.I),
    "systemic": re.compile(r"intravenous|\bIV\b|infusion|systemic|peripheral vein|hepatic artery|portal vein", re.I),
}

LTFU_RE = re.compile(
    r"long[- ]term follow|follow[- ]?up study|\bLTFU\b|extension study|rollover|roll-over|long[- ]term safety study|"
    r"long[- ]term outcomes? study", re.I)


def call_route(text):
    """Return the route class of a non-ocular record from its intervention and arm text."""
    hits = {k for k, rx in ROUTE_PATTERNS.items() if rx.search(text)}
    local = hits & {"local_cns", "intramuscular", "other_local"}
    if "systemic" in hits and not local:
        return "systemic"
    if len(local) == 1 and "systemic" not in hits:
        return next(iter(local))
    if local and "systemic" in hits:
        return "mixed"
    if len(local) > 1:
        return "mixed"
    return "unclassified"


# --------------------------------------------------------------------------------------------------------------
# Statistics
# --------------------------------------------------------------------------------------------------------------
def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def fisher(k1, n1, k2, n2):
    """Two-sided Fisher exact test of k1/n1 against k2/n2. Returns (sample OR, p, Woolf-Haldane 95% CI)."""
    t = [[k1, n1 - k1], [k2, n2 - k2]]
    o, p = fisher_exact(t)
    a, b, c, d = (x + 0.5 for x in (k1, n1 - k1, k2, n2 - k2))
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    lo, hi = (math.exp(math.log(a * d / (b * c)) + s * 1.959963984540054 * se) for s in (-1, 1))
    return float(o), float(p), (lo, hi)


def exact_or_ci(k1, n1, k2, n2, alpha=0.05):
    """Conditional maximum-likelihood odds ratio interval (exact, as in R fisher.test) via scipy."""
    from scipy.stats.contingency import odds_ratio
    r = odds_ratio([[k1, n1 - k1], [k2, n2 - k2]], kind="conditional")
    ci = r.confidence_interval(confidence_level=1 - alpha)
    return float(r.statistic), (float(ci.low), float(ci.high))


def mantel_haenszel(strata):
    """strata: list of (k1, n1, k2, n2). Returns MH OR, Robins-Breslow-Greenland 95% CI, and the
    Cochran-Mantel-Haenszel chi-square p (asymptotic, no continuity correction)."""
    from statsmodels.stats.contingency_tables import StratifiedTable
    tabs = [np.array([[k1, n1 - k1], [k2, n2 - k2]], dtype=float) for k1, n1, k2, n2 in strata
            if n1 > 0 and n2 > 0]
    st = StratifiedTable(tabs)
    lo, hi = st.oddsratio_pooled_confint()
    return float(st.oddsratio_pooled), (float(lo), float(hi)), float(st.test_null_odds().pvalue)


def r3(x):
    return float(f"{x:.3g}")
