#!/usr/bin/env python3
"""Trace every number in a bet's web copy to its source.

    python3 tools/check_numbers.py <slug>

Every number in the text fields of content/bets/<slug>.json (title, card, significance, summary, figure caption and
alt text, evidence, terms, followups, prior_art, data) must either

  - match a value in analysis/<slug>/numbers.json at the precision shown (a fraction may be shown as a percentage,
    and a sign may be dropped when the text says "lower" or "fell"), or
  - be listed in analysis/<slug>/cited_numbers.tsv, a tab-separated file with the header
        number<TAB>field<TAB>source<TAB>note
    where `source` is a reference number from the JSON (e.g. "[3]"), "parameter" for a threshold or setting of the
    analysis (at least 50 reads), or "identifier" for things that are not measurements (exon 16, chromosome 3,
    phase 3, Figure 1, a transcript name, a trial registration number).
P-values and other numbers written as "2.1 × 10⁻¹²" are compared as whole numbers.

Reference text and URLs are not checked. Bare four-digit years between 1950 and 2030 are skipped. The script prints
each unmatched number with its context and exits with status 1 if any remain.
"""
import csv
import json
import math
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
NUM = re.compile(r"(?<![\w.\-−/*])([-−–]?)(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)?(\s?%)?(?![\w])")
SUPER = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
SCI = re.compile(r"(\d+(?:\.\d+)?)\s?[×x]\s?10\s?([-−]?\d+)")


def flatten(x, out):
    if isinstance(x, dict):
        for v in x.values():
            flatten(v, out)
    elif isinstance(x, list):
        for v in x:
            flatten(v, out)
    elif isinstance(x, bool):
        return
    elif isinstance(x, (int, float)):
        if not (isinstance(x, float) and math.isnan(x)):
            out.append(float(x))
    elif isinstance(x, str):
        for m in NUM.finditer(x):
            out.append(float((m.group(1).replace("−", "-").replace("–", "-")) + m.group(2).replace(",", "") + (m.group(3) or "")))


def texts(bet):
    """Yield (field, text) for every checked text field."""
    for k in ("title", "short", "card", "significance", "summary", "prior_art"):
        if bet.get(k):
            yield k, bet[k]
    figs = bet.get("figures") or ([bet["figure"]] if bet.get("figure") else [])
    for n, fig in enumerate(figs):
        for k in ("alt", "caption"):
            if fig.get(k):
                yield f"figures[{n}].{k}", fig[k]
    for i, e in enumerate(bet.get("evidence", [])):
        for k in ("heading", "body", "limitations", "data", "method"):
            if e.get(k):
                yield f"evidence[{i}].{k}", e[k]
    for i, x in enumerate(bet.get("against", [])):          # caveats and counter-evidence
        for k in ("heading", "body"):
            yield f"against[{i}].{k}", x[k]
    for i, lv in enumerate(bet["terms"]["levels"]):         # levels of future research
        for k in ("title", "plan", "outcomes"):
            yield f"terms.levels[{i}].{k}", lv[k]
    for i, f in enumerate(bet.get("followups", [])):
        yield f"followups[{i}].q", f.get("q", "")
        yield f"followups[{i}].a", f.get("a", "")
    for i, d in enumerate(bet.get("data", [])):
        yield f"data[{i}]", f"{d.get('name', '')} {d.get('detail', '')}"


def matches(shown, decimals, is_pct, values):
    tol = 0.5 * 10 ** (-decimals) + 1e-9
    for v in values:
        for cand in (v, abs(v), 100 * v, 100 * abs(v)):
            if abs(cand - abs(shown)) <= tol or abs(cand - shown) <= tol:
                return True
    return False


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    slug = sys.argv[1]
    bet = json.load(open(REPO / "content" / "bets" / f"{slug}.json"))
    values = []
    flatten(json.load(open(REPO / "analysis" / slug / "numbers.json")), values)
    cited = set()
    cpath = REPO / "analysis" / slug / "cited_numbers.tsv"
    if cpath.exists():
        for row in csv.DictReader(open(cpath), delimiter="\t"):
            cited.add(row["number"].strip().rstrip("%").strip().replace(",", "").replace("−", "-"))
    bad, n = [], 0
    for field, text in texts(bet):
        t = re.sub(r"\[\d+(?:[,–-]\s?\d+)*\]", " ", text.translate(SUPER))   # drop citation markers
        for m in SCI.finditer(t):          # scientific notation: compare the whole value, relative precision
            n += 1
            mant, exp = m.group(1), int(m.group(2).replace("−", "-"))
            val = float(mant) * 10 ** exp
            d = len(mant.split(".")[1]) if "." in mant else 0
            rel = 0.5 * 10 ** (-d) / float(mant) + 1e-9
            if mant + "e" + str(exp) in cited or any(v and abs(abs(v) - val) <= rel * val for v in values):
                continue
            bad.append(f"{field}: {m.group(0)!r}  ...{t[max(0, m.start() - 50):m.end() + 30]}...")
        t = SCI.sub(" ", t)
        for m in NUM.finditer(t):
            sign, whole, frac, pct = m.groups()
            raw = whole.replace(",", "") + (frac or "")
            val = float(("-" if sign else "") + raw)
            if not frac and not pct and 1950 <= val <= 2030 and "," not in whole:
                continue
            n += 1
            key = ("-" if sign else "") + raw
            if raw in cited or key in cited:
                continue
            decimals = len(frac) - 1 if frac else 0
            if matches(val, decimals, bool(pct), values):
                continue
            a, b = max(0, m.start() - 50), min(len(t), m.end() + 30)
            bad.append(f"{field}: {m.group(0).strip()!r}  ...{t[a:b]}...")
    for x in bad:
        print("UNMATCHED", x)
    print(f"{slug}: {n} numbers checked, {len(bad)} unmatched")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
