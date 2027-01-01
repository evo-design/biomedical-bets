"""Scan GenCC for assertions whose cited papers never name the asserted gene but do name a relative of it.

Universe: GenCC rows classified Limited or Moderate that cite at least one PMID. A row is flagged when (a) no cited
title or abstract names the asserted gene (approved symbol, HGNC alias, or previous symbol; case-insensitive, whole
word), and (b) at least one cited title or abstract names another approved symbol of at least three characters that
shares an HGNC gene group with the asserted gene (exact upper-case or mouse-style capitalization, whole word).
A stricter version uses titles only. The ZFP36L1 assertion for oocyte maturation defect 13 must be flagged under both.
Ten flagged rows (other than that one) are drawn at random (seed 31) for reading; their classification, made by a
large language model (Claude Opus 5.5, Anthropic) after reading the cited papers, is stored in scan_review_labels.tsv.
Writes results/scan_all_rows.tsv, results/scan_flagged.tsv, results/scan_sample.tsv, results/scan_summary.json.
"""
import collections
import json
import re

import pandas as pd

from common import DATA, HERE, RES

g = pd.read_csv(DATA / "gencc" / "gencc_submissions.tsv", sep="\t", dtype=str)
u = g[g.classification_title.isin(["Limited", "Moderate"])].copy()
n_lm = len(u)
u["pmids"] = u.submitted_as_pmids.fillna("").apply(lambda s: sorted(set(re.findall(r"\d{5,9}", s))))
u = u[u.pmids.str.len() > 0].copy()
cache = {}
for line in open(DATA / "pubmed" / "pubmed_cache.jsonl"):
    r = json.loads(line)
    cache[r["pmid"]] = r
allp = sorted({p for ps in u.pmids for p in ps})
missing = [p for p in allp if p not in cache]
if missing:
    raise RuntimeError(f"{len(missing)} cited PMIDs are not in the PubMed cache; run fetch_data.sh")
h = pd.read_csv(DATA / "hgnc" / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
h = h[h.status == "Approved"]
names, groups = {}, {}
for r in h.itertuples():
    al = [a for f in (r.alias_symbol, r.prev_symbol) for a in str(f).split("|") if a and a != "nan"]
    names[r.symbol] = [r.symbol] + al
    groups[r.symbol] = [x for x in str(r.gene_group).split("|") if x and x != "nan"]
members = collections.defaultdict(set)
for s, gs in groups.items():
    for x in gs:
        members[x].add(s)


def ci_rx(ns):
    return re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(n) for n in sorted(ns, key=len, reverse=True)) + r")(?![A-Za-z0-9])", re.I)


def par_rx(ps):
    forms = set()
    for p in ps:
        forms.add(p)
        forms.add(p[0] + p[1:].lower())
    return re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(f) for f in sorted(forms, key=len, reverse=True)) + r")(?![A-Za-z0-9])")


rows = []
for r in u.itertuples():
    G = r.gene_symbol
    if G not in names:
        rows.append({"uuid": r.uuid, "gene": G, "status": "symbol_not_in_HGNC"})
        continue
    par = sorted(set().union(*[members[x] for x in groups[G]]) - {G}) if groups[G] else []
    par = [p for p in par if len(p) >= 3]
    grx, prx = ci_rx(names[G]), (par_rx(par) if par else None)
    res = {}
    for mode in ("ta", "t"):
        texts = [(cache[p]["title"] + " " + cache[p]["abstract"]) if mode == "ta" else cache[p]["title"] for p in r.pmids]
        gm = any(grx.search(t) for t in texts)
        pm = sorted({m.group(1) for t in texts for m in (prx.finditer(t) if prx else [])})
        res[mode] = (gm, pm)
    rows.append({"uuid": r.uuid, "gene": G, "disease": r.disease_title, "classification": r.classification_title,
                 "submitter": r.submitter_title, "pmids": ",".join(r.pmids), "n_paralogs": len(par),
                 "gene_named_ta": res["ta"][0], "relatives_ta": "|".join(res["ta"][1]), "flag_ta": (not res["ta"][0]) and bool(res["ta"][1]),
                 "gene_named_t": res["t"][0], "relatives_t": "|".join(res["t"][1]), "flag_t": (not res["t"][0]) and bool(res["t"][1]),
                 "status": "ok"})
o = pd.DataFrame(rows)  # GenCC export order; the random sample below is drawn in this order
o.sort_values("uuid").to_csv(RES / "scan_all_rows.tsv", sep="\t", index=False)
ok = o[o.status == "ok"]
f = ok[ok.flag_ta.astype(bool)]
f.sort_values("uuid").to_csv(RES / "scan_flagged.tsv", sep="\t", index=False)
pc = ok[(ok.gene == "ZFP36L1") & ok.disease.str.contains("oocyte maturation defect 13")]
assert len(pc) == 1
out = {"limited_moderate_rows": n_lm, "universe_rows": int(len(u)), "unique_pmids": len(allp),
       "pmids_without_abstract": sum(1 for p in allp if not cache[p]["abstract"]),
       "pmids_not_returned": sum(1 for p in allp if cache[p].get("missing")),
       "rows_all_pmids_without_abstract": int(sum(all(not cache[p]["abstract"] for p in ps) for ps in ok.pmids.str.split(","))),
       "rows_all_pmids_not_returned": int(sum(all(cache[p].get("missing") for p in ps) for ps in ok.pmids.str.split(","))),
       "flagged_citing_pmid_without_abstract": int(sum(any(not cache[p]["abstract"] for p in ps) for ps in f.pmids.str.split(","))),
       "rows_symbol_not_in_hgnc": int((o.status != "ok").sum()), "rows_evaluated": int(len(ok)),
       "flagged_ta": int(len(f)), "flagged_t": int(ok.flag_t.astype(bool).sum()),
       "flagged_ta_frac": len(f) / len(ok),
       "flagged_ta_by_submitter": f.submitter.value_counts().sort_index().to_dict(),
       "flagged_ta_by_class": f.classification.value_counts().sort_index().to_dict(),
       "positive_control_flag_ta": bool(pc.flag_ta.iloc[0]), "positive_control_flag_t": bool(pc.flag_t.iloc[0])}
cand = f[~((f.gene == "ZFP36L1") & f.disease.str.contains("maturation defect 13"))]
samp = cand.sample(n=10, random_state=31)
samp.sort_values("uuid").to_csv(RES / "scan_sample.tsv", sep="\t", index=False)
lab = pd.read_csv(HERE / "scan_review_labels.tsv", sep="\t", comment="#", dtype=str)
mrg = samp[["gene", "disease", "submitter"]].merge(lab, on=["gene", "disease", "submitter"], how="left")
if mrg.label.isna().any():
    raise RuntimeError("sampled rows without a review label:\n" + mrg[mrg.label.isna()].to_string())
out["sample_labels"] = mrg.label.value_counts().sort_index().to_dict()
out["sample_misattribution_genes"] = sorted(mrg[mrg.label == "apparent misattribution"].gene)
print(json.dumps(out, indent=1))
json.dump(out, open(RES / "scan_summary.json", "w"), indent=1, sort_keys=True)
