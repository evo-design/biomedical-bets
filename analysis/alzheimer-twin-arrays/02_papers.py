#!/usr/bin/env python3
"""Step 2: how published papers used GSE44770, checked against today's full texts.

propagation_curated.tsv is the reading record: each paper that names GSE44770 and uses it together with GSE33000,
classed by one reader from its methods and results as
  A  a model or gene set derived in GSE33000 is tested on GSE44770 as external, independent or test validation
     (training_on_GSE33000 = stated, or inferred where the paper lists GSE33000 among its training sets only by
     elimination);
  B  derived elsewhere, with GSE33000 and GSE44770 used as two separate validation cohorts;
  C  GSE33000 and GSE44770 pooled, merged or meta-analysed as separate data sets;
  aware  GSE44770 set aside because it shares samples with GSE33000.
This script checks that every quoted passage occurs verbatim in the downloaded full text (PMC XML without its
reference list) or Europe PMC abstract, that each refitted gene list (paper_models.tsv) and reported AUC appears in
its paper, and counts the classes. It also counts the Europe PMC records that mention GSE44770.

Writes results/propagation_checked.tsv, results/propagation_summary.json and results/paper_models_checked.tsv.
"""
import json

import pandas as pd

from common import DL, HERE, RES, paper_text

RES.mkdir(exist_ok=True)
cur = pd.read_csv(HERE / "propagation_curated.tsv", sep="\t", dtype=str).fillna("")
rows = []
for r in cur.itertuples():
    t = paper_text(r.source_id)
    quotes = [q.strip() for q in r.quotes.split("||")]
    found = [q in t for q in quotes]
    rows.append({"category": r.category, "source_id": r.source_id, "doi": r.doi, "paper": r.paper,
                 "training_on_GSE33000": r.training_on_GSE33000, "n_quotes": len(quotes),
                 "n_quotes_found": int(sum(found)), "mentions_GSE44770": "GSE44770" in t,
                 "mentions_GSE33000": "GSE33000" in t, "text_chars": len(t)})
    if not all(found):
        print(f"WARNING {r.source_id}: quote not found verbatim: {[q for q, f in zip(quotes, found) if not f]}")
chk = pd.DataFrame(rows)
chk.to_csv(RES / "propagation_checked.tsv", sep="\t", index=False)
ok = chk[chk.n_quotes_found == chk.n_quotes]
cnt = ok.category.value_counts().to_dict()
summary = {
    "n_papers_listed": int(len(chk)), "n_papers_all_quotes_verified": int(len(ok)),
    "n_quotes": int(chk.n_quotes.sum()), "n_quotes_found": int(chk.n_quotes_found.sum()),
    "A": int(cnt.get("A", 0)), "B": int(cnt.get("B", 0)), "C": int(cnt.get("C", 0)), "aware": int(cnt.get("aware", 0)),
    "A_stated": int(((ok.category == "A") & (ok.training_on_GSE33000 == "stated")).sum()),
    "A_inferred": int(((ok.category == "A") & (ok.training_on_GSE33000 == "inferred")).sum()),
    "A_full_text": int(((ok.category == "A") & ok.source_id.str.startswith("PMC")).sum()),
    "A_abstract_only": int(((ok.category == "A") & ok.source_id.str.startswith("ABS:")).sum()),
}
summary["ABC"] = summary["A"] + summary["B"] + summary["C"]
summary["years"] = {}

# Europe PMC corpus that mentions GSE44770
s = json.load(open(DL / "epmc" / "GSE44770_search.json"))
hits = s["resultList"]["result"]
summary["epmc_hitcount"] = int(s["hitCount"])
summary["epmc_records_returned"] = len(hits)
summary["epmc_with_pmcid"] = int(sum(1 for h in hits if h.get("pmcid")))
if summary["epmc_records_returned"] < summary["epmc_hitcount"]:
    print("WARNING: Europe PMC returned fewer records than its hit count")
years = {}
for h in hits:
    key = "PMC" + h["pmcid"][3:] if h.get("pmcid") else f"ABS:{h.get('id')}"
    years[key] = h.get("pubYear")
ab = ok[ok.category.isin(["A", "B", "C"])]
yrs = [int(years[i]) for i in ab.source_id if i in years and years[i]]
summary["ABC_in_epmc_search"] = int(sum(i in years for i in ab.source_id))
summary["ABC_year_min"] = min(yrs)
summary["ABC_year_max"] = max(yrs)
summary["ABC_since_2025"] = int(sum(y >= 2025 for y in yrs))
summary["A_in_epmc_search"] = int(sum(i in years for i in ok[ok.category == "A"].source_id))
del summary["years"]
json.dump(summary, open(RES / "propagation_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1))
print(chk[["category", "source_id", "n_quotes", "n_quotes_found", "training_on_GSE33000"]].to_string())

# the refitted gene lists and the AUCs they report must appear in the papers
pm = pd.read_csv(HERE / "paper_models.tsv", sep="\t", dtype=str).fillna("")
out = []
for p in pm.itertuples():
    t = paper_text(p.source_id)
    genes = p.genes.split(",")
    out.append({"source_id": p.source_id, "label": p.label, "genes_found": sum(g in t for g in genes),
                "n_genes": len(genes), "reported_auc": p.reported_auc_GSE44770,
                "reported_auc_found": (p.reported_auc_GSE44770 in t) if p.reported_auc_GSE44770 else ""})
    missing = [g for g in genes if g not in t]
    if missing:
        print(f"WARNING {p.source_id}: genes not found in text: {missing}")
pmc = pd.DataFrame(out)
pmc.to_csv(RES / "paper_models_checked.tsv", sep="\t", index=False)
print(pmc.to_string())
