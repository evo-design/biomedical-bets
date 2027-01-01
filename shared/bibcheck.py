#!/usr/bin/env python3
"""Verify references against CrossRef and fetch BibTeX by DOI content negotiation (doi.org).
Input TSV columns: key, ref (a DOI, or 'Q:' + free-text bibliographic query), expect (a few words that must appear in the title).
For a DOI: prints CrossRef title / year / first author / journal and whether `expect` matches; with --fetch writes the BibTeX
(key replaced by ours) to the output .bib. For a query: prints the top 3 CrossRef matches (DOI, year, title) to choose from.
Network calls fail loudly (no silent fallbacks)."""
import sys, json, re, time, argparse, urllib.request, urllib.parse, urllib.error

UA = {"User-Agent": "bibcheck/0.1"}


def get(url, accept=None, tries=6):
    """GET with backoff on HTTP 429 (rate limit) only; every other error, and the last 429, propagate."""
    h = dict(UA)
    if accept:
        h["Accept"] = accept
    for k in range(tries):
        req = urllib.request.Request(url, headers=h)
        try:
            with urllib.request.urlopen(req, timeout=40) as r:
                return r.read().decode("utf-8")
        except urllib.error.HTTPError as e:
            if e.code != 429 or k == tries - 1:
                raise
            wait = 5 * 2 ** k
            print(f"   (HTTP 429; retry in {wait} s)", file=sys.stderr, flush=True)
            time.sleep(wait)


def crossref(doi):
    return json.loads(get("https://api.crossref.org/works/" + urllib.parse.quote(doi)))["message"]


def summary(m):
    t = " ".join(m.get("title") or [""])
    y = (m.get("issued", {}).get("date-parts") or [[None]])[0][0]
    a = m.get("author") or []
    fa = a[0].get("family", a[0].get("name", "")) if a else ""
    j = " ".join(m.get("container-title") or [""])
    return t, y, fa, j


ap = argparse.ArgumentParser()
ap.add_argument("tsv"); ap.add_argument("--fetch", default=None, help="write BibTeX of verified DOIs here")
a = ap.parse_args()
out = []
for line in open(a.tsv):
    if not line.strip() or line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    key, ref = f[0], f[1]
    expect = f[2] if len(f) > 2 else ""
    if ref.startswith("Q:"):
        q = urllib.parse.quote(ref[2:])
        items = json.loads(get(f"https://api.crossref.org/works?query.bibliographic={q}&rows=3"))["message"]["items"]
        print(f"QUERY {key}: {ref[2:]}")
        for it in items:
            t, y, fa, j = summary(it)
            print(f"   {it['DOI']} | {y} | {fa} | {j[:40]} | {t[:110]}")
        time.sleep(2.0)
        continue
    m = crossref(ref)
    t, y, fa, j = summary(m)
    ok = all(w.lower() in t.lower() for w in expect.split("|") if w) if expect else None
    print(f"{'OK  ' if ok else ('??  ' if ok is None else 'MISS')} {key}: {ref} | {y} | {fa} | {j[:45]} | {t[:120]}")
    if a.fetch and ok:
        bib = get("https://doi.org/" + ref, accept="application/x-bibtex; charset=utf-8").strip()
        bib = re.sub(r"^@(\w+)\{[^,]*,", lambda mm: "@" + mm.group(1) + "{" + key + ",", bib, count=1)
        out.append(bib)
    time.sleep(1.0)
if a.fetch:
    open(a.fetch, "w").write("\n\n".join(out) + "\n")
    print(f"wrote {len(out)} entries to {a.fetch}")
