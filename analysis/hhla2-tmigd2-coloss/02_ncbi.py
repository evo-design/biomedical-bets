"""Compare TOGA calls with NCBI RefSeq protein models for HHLA2 and TMIGD2 (second annotation resource).

Reads the E-utilities summaries saved by 00_ncbi.py (DATA/ncbi/*.json) and results/toga_preferred.tsv. Keeps records
whose title names the protein (HERV-H LTR-associating protein 2; transmembrane and immunoglobulin domain-containing
protein 2), and reports per species and gene the number of models, the longest model length, whether any model is
titled "LOW QUALITY PROTEIN" (RefSeq's flag for models corrected for frameshifts or premature stops in the genome),
and the TOGA call of the species' preferred assembly. Where curated NP_ records exist (human), the longest is
taken among them. `low_quality` refers to the longest (plotted) model; `any_low_quality` to any matching model.
Writes results/refseq_check.tsv.
"""
import json

import pandas as pd

from common import NCBI, NCBI_SPECIES, RES

NAMES = {"HHLA2": "HERV-H LTR-associating protein 2",
         "TMIGD2": "transmembrane and immunoglobulin domain-containing protein 2"}
P = pd.read_csv(RES / "toga_preferred.tsv", sep="\t").set_index("species")
rows = []
for sp in NCBI_SPECIES:
    label = "_".join(sp.split()[:2])   # 01_toga.py keys species by binomial
    for gene in ("HHLA2", "TMIGD2"):
        d = json.load(open(NCBI / f"{sp.replace(' ', '_')}__{gene}.json"))
        recs = []
        if d["esummary"]:
            res = d["esummary"]["result"]
            recs = [res[u] for u in res["uids"] if NAMES[gene].lower() in res[u]["title"].lower()]
            other = [res[u]["title"] for u in res["uids"] if NAMES[gene].lower() not in res[u]["title"].lower()]
            for t in other:
                print(f"note: {sp} {gene}: record without the protein name skipped: {t}")
        curated = [x for x in recs if x["caption"].startswith("NP_")]   # human: curated NP_ records only
        pool = curated or recs
        longest = max(pool, key=lambda x: int(x["slen"])) if pool else None
        rows.append(dict(species=sp, gene=gene, n_models=len(recs),
                         longest_aa=int(longest["slen"]) if longest else 0,
                         longest_accession=longest["caption"] if longest else "",
                         low_quality=bool(longest) and "LOW QUALITY" in longest["title"],
                         any_low_quality=any("LOW QUALITY" in x["title"] for x in recs),
                         toga=P.loc[label, gene] if label in P.index else "no assembly"))
R = pd.DataFrame(rows)
R.to_csv(RES / "refseq_check.tsv", sep="\t", index=False)
print(R.to_string())
