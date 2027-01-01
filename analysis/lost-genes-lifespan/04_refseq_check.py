#!/usr/bin/env python3
"""Step 04: check TOGA loss calls of the leading positive-direction genes against NCBI RefSeq annotations.

For each gene in results/top_positive_loss_calls.tsv, the NCBI Datasets v2 ortholog list of the human gene is matched
to the species whose call made the gene count as lost. For matched species, the RefSeq protein products are listed
(product report) and their FASTA deflines fetched (E-utilities) to see whether a model is flagged "LOW QUALITY
PROTEIN" (RefSeq corrected a frameshift or stop in the genome). A species contradicts the loss call when it has a
RefSeq protein of at least 90% of the human MANE Select length that is not flagged low quality.
Responses are read from DATA/<slug>/ncbi/, which fetch_data.sh fills from ncbi_responses_20261227.tar.xz (the responses
retrieved on December 27, 2026) and ncbi_responses_20261228.tar.xz (the 4 IL40 responses, retrieved December 28, 2026). The step makes no network call unless NCBI_REFRESH=1 is set, in which case missing
responses are fetched from NCBI (RefSeq changes over time, so results may then differ from the page).
Output: results/refseq_loss_check.tsv
"""
import json
import os
import time
import urllib.request

import pandas as pd

from lglib import DATA, HGNC, RES, SLUG

CACHE = DATA / SLUG / "ncbi"
CACHE.mkdir(parents=True, exist_ok=True)
DS = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def cached(name, url):
    f = CACHE / name
    if not f.exists() or f.stat().st_size == 0:
        if os.environ.get("NCBI_REFRESH") != "1":
            raise RuntimeError(f"missing local NCBI response {f}; run fetch_data.sh (or set NCBI_REFRESH=1 to query NCBI)")
        for attempt in range(5):
            try:
                with urllib.request.urlopen(url, timeout=120) as r:
                    data = r.read()
                break
            except Exception as e:  # retry transient network errors, then fail loudly
                print(f"WARNING: {url} failed ({e}); retry {attempt + 1}", flush=True)
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"could not fetch {url}")
        f.write_bytes(data)
        time.sleep(0.4)
    return f.read_text()


def products(gene_ids):
    out = []
    gene_ids = sorted(set(gene_ids), key=int)
    for i in range(0, len(gene_ids), 20):
        chunk = gene_ids[i:i + 20]
        d = json.loads(cached(f"product_{chunk[0]}_{len(chunk)}.json", f"{DS}/gene/id/{','.join(chunk)}/product_report"))
        got = {rep["product"]["gene_id"] for rep in d.get("reports", [])}
        if set(chunk) - got:
            raise RuntimeError(f"no product report for gene ids {sorted(set(chunk) - got)}")
        for rep in d.get("reports", []):
            p = rep["product"]
            for tr in p.get("transcripts", []):
                pr = tr.get("protein")
                if pr:
                    out.append(dict(gene_id=p["gene_id"], taxname=p.get("taxname"), protein=pr["accession_version"],
                                    length=pr.get("length"), mane=tr.get("select_category") == "MANE_SELECT"))
    return pd.DataFrame(out)


def deflines(accs):
    accs = sorted(set(accs))
    lines = {}
    for i in range(0, len(accs), 100):
        chunk = accs[i:i + 100]
        txt = cached(f"fasta_{chunk[0]}_{len(chunk)}.txt", f"{EU}?db=protein&id={','.join(chunk)}&rettype=fasta")
        for l in txt.splitlines():
            if l.startswith(">"):
                acc = l[1:].split()[0]
                lines[acc] = l
    missing = set(accs) - set(lines)
    if missing:
        raise RuntimeError(f"no FASTA defline for {sorted(missing)[:5]}")
    return lines


calls = pd.read_csv(RES / "top_positive_loss_calls.tsv", sep="\t")
hg = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "entrez_id"]).dropna()
s2id = dict(zip(hg.symbol, hg.entrez_id))
rows = []
for sym in sorted(calls.symbol.unique()):
    hid = s2id[sym]
    hp = products([hid])
    hlen = int(hp[hp.mane].length.max())
    orth = json.loads(cached(f"orthologs_{hid}.json", f"{DS}/gene/id/{hid}/orthologs?page_size=1000"))
    if "next_page_token" in orth:
        raise RuntimeError(f"ortholog list for {sym} has more than one page")
    o = pd.DataFrame([dict(gene_id=r["gene"]["gene_id"], taxname=r["gene"].get("taxname", "")) for r in orth["reports"]])
    o["binom"] = o.taxname.str.split().str[:2].str.join(" ")
    sub = calls[calls.symbol == sym].drop_duplicates("species")
    sub = sub.assign(binom=sub.species.str.split().str[:2].str.join(" "))
    m = sub.merge(o[["binom", "gene_id"]].drop_duplicates("binom"), on="binom", how="left")
    have = m.dropna(subset=["gene_id"])
    pr = products(sorted(have.gene_id.unique())) if len(have) else pd.DataFrame(columns=["gene_id", "protein", "length"])
    dl = deflines(pr.protein.tolist()) if len(pr) else {}
    for r in m.itertuples():
        row = dict(symbol=sym, species=r.species, status=r.status, order=r.order, scans=";".join(
            sorted(calls[(calls.symbol == sym) & (calls.species == r.species)].scan.unique())), human_len=hlen,
            refseq_gene=pd.notna(r.gene_id), n_proteins=0, max_len=None, max_len_ratio=None, low_quality_all=None,
            max_good_len=None, full_length_good=False)
        if pd.notna(r.gene_id):
            pp = pr[pr.gene_id == r.gene_id].copy()
            pp["lowq"] = pp.protein.map(lambda a: "LOW QUALITY PROTEIN" in dl[a])
            good = pp[~pp.lowq]
            row.update(n_proteins=len(pp), max_len=int(pp.length.max()) if len(pp) else None,
                       max_len_ratio=float(pp.length.max() / hlen) if len(pp) else None,
                       low_quality_all=bool(pp.lowq.all()) if len(pp) else None,
                       max_good_len=int(good.length.max()) if len(good) else None,   # longest protein not flagged low quality
                       full_length_good=bool(len(good) and good.length.max() >= 0.9 * hlen))
        rows.append(row)
    print(sym, "human", hlen, "aa;", f"{len(m)} species called lost, {int(m.gene_id.notna().sum())} with a RefSeq gene", flush=True)
out = pd.DataFrame(rows).sort_values(["symbol", "species"])
out.to_csv(RES / "refseq_loss_check.tsv", sep="\t", index=False, float_format="%.4g")
print(out.to_string())
