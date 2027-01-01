#!/usr/bin/env python3
"""Step 05: compare TOGA's TNFRSF6B calls with NCBI RefSeq gene annotations.

A species counts as RefSeq-annotated when NCBI lists an ortholog of ARL5A (a gene kept across mammals) for it; for
those species, we record whether NCBI also lists a TNFRSF6B ortholog and, for TOGA-lost species, whether its protein
models are flagged "LOW QUALITY PROTEIN" (RefSeq corrected a frameshift or premature stop in the genome to build the
model). The NCBI Datasets v2 and E-utilities responses (retrieved December 27, 2026) are downloaded by fetch_data.sh
into DATA/<slug>/ncbi/; this step makes no network calls and stops if a response is missing or differs from the copy
used for the page (NCBI revises its ortholog lists and gene models).
Outputs: results/tnfrsf6b_refseq.tsv (per species), results/tnfrsf6b_refseq_summary.json
"""
import hashlib
import json

import pandas as pd

from lglib import DATA, RES, SLUG

CACHE = DATA / SLUG / "ncbi"
GENES = {"TNFRSF6B": "8771", "ARL5A": "26225"}
MD5 = {  # md5 of the NCBI responses used for the page (also listed in README.md)
    "orthologs_8771.json": "f4c7c1ff647581e7e5d54ca87f661def",
    "orthologs_26225.json": "f6d3b5500a027b83ce41b5c23a642f62",
    "product_8771.json": "cf0d615e3c9982ea2a02d8b36e0b2c88",
    "product_102544787.json": "821711ea2edb6b1b1d9b7e37760d8b59",
    "product_103069573.json": "8e432858914162ea0a1be92043ba030d",
    "product_105886771.json": "ed1c5b2dbc6af6f1f76550ec6fc974d2",
    "product_116147336.json": "4edc8cd944d5aba7382c5f8a13db1d5f",
    "product_143680703.json": "9784616f0be364628fab9efd479fb42b",
    "fasta_tnfrsf6b_lost_5.txt": "04719e1a151a6c9024693fb9e212c72e",
}


def cached(name):
    f = CACHE / name
    if not f.exists() or f.stat().st_size == 0:
        raise SystemExit(f"missing NCBI response {f}; run fetch_data.sh (the step needs exactly the files in MD5)")
    data = f.read_bytes()
    if hashlib.md5(data).hexdigest() != MD5.get(name):
        raise SystemExit(f"NCBI response {f} differs from the copy used for the page (md5 {hashlib.md5(data).hexdigest()})")
    return data.decode()


orth = {}
for sym, gid in GENES.items():
    d = json.loads(cached(f"orthologs_{gid}.json"))
    if "next_page_token" in d:
        raise RuntimeError(f"ortholog list for {sym} has more than one page")
    o = pd.DataFrame([dict(gene_id=r["gene"]["gene_id"], taxname=r["gene"].get("taxname", "")) for r in d["reports"]])
    o["binom"] = o.taxname.str.split().str[:2].str.join(" ")
    orth[sym] = o.drop_duplicates("binom").set_index("binom").gene_id
    print(sym, "NCBI orthologs", len(o), flush=True)

sp = pd.read_csv(RES / "tnfrsf6b_species.tsv", sep="\t")
sp = sp[sp.status.isin(["I", "PI", "L"])].copy()
sp["binom"] = sp.Species.str.split().str[:2].str.join(" ")
sp["annotated"] = sp.binom.isin(orth["ARL5A"].index)
sp["refseq_tnfrsf6b"] = sp.binom.isin(orth["TNFRSF6B"].index)
sp["tnfrsf6b_gene_id"] = sp.binom.map(orth["TNFRSF6B"])

# protein models of TNFRSF6B in TOGA-lost species: lengths and low-quality flags
lost_ids = sorted(sp[(sp.status == "L") & sp.refseq_tnfrsf6b].tnfrsf6b_gene_id.unique())
prot = []
for gid in lost_ids + [GENES["TNFRSF6B"]]:
    d = json.loads(cached(f"product_{gid}.json"))
    for rep in d.get("reports", []):
        p = rep["product"]
        for tr in p.get("transcripts", []):
            pr = tr.get("protein")
            if pr:
                prot.append(dict(gene_id=gid, protein=pr["accession_version"], length=pr.get("length"),
                                 mane=tr.get("select_category") == "MANE_SELECT"))
prot = pd.DataFrame(prot)
human_len = int(prot[(prot.gene_id == GENES["TNFRSF6B"]) & prot.mane].length.max())
accs = sorted(prot[prot.gene_id != GENES["TNFRSF6B"]].protein.unique())
defl = {}
if accs:
    txt = cached(f"fasta_tnfrsf6b_lost_{len(accs)}.txt")
    defl = {l[1:].split()[0]: l for l in txt.splitlines() if l.startswith(">")}
    if set(accs) - set(defl):
        raise RuntimeError(f"missing deflines for {sorted(set(accs) - set(defl))}")
prot["low_quality"] = prot.protein.map(lambda a: "LOW QUALITY PROTEIN" in defl.get(a, ""))
g = prot[prot.gene_id != GENES["TNFRSF6B"]].groupby("gene_id").agg(n_models=("protein", "size"), max_len=("length", "max"),
                                                                   all_low_quality=("low_quality", "all"))
sp = sp.merge(g, left_on="tnfrsf6b_gene_id", right_index=True, how="left")
sp.drop(columns=["binom"]).to_csv(RES / "tnfrsf6b_refseq.tsv", sep="\t", index=False, float_format="%.6g")
lostA = sp[(sp.status == "L") & sp.annotated]
intA = sp[sp.status.isin(["I", "PI"]) & sp.annotated]
lm = lostA[lostA.refseq_tnfrsf6b]
S = dict(human_len=human_len, lost_annotated=len(lostA), lost_with_model=int(lostA.refseq_tnfrsf6b.sum()),
         lost_models_all_low_quality=int(lm.all_low_quality.fillna(False).astype(bool).sum()),
         lost_model_species=sorted(lm.Species.tolist()),
         intact_annotated=len(intA), intact_with_model=int(intA.refseq_tnfrsf6b.sum()))
print(json.dumps(S, indent=1))
json.dump(S, open(RES / "tnfrsf6b_refseq_summary.json", "w"), indent=1, sort_keys=True)
