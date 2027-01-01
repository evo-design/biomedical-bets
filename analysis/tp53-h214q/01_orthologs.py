#!/usr/bin/env python3
"""Step 01: residue at human p53 position 214 across NCBI TP53 orthologs, human p63/p73, an opossum p53 cDNA, and the
raw genomic codon in four mustelid assemblies.

Each ortholog gene's proteins are aligned globally to human NP_000537.3 (BLOSUM62, gap open -10, extend -0.5, free end
gaps); the protein with the best score is kept. An ortholog passes QC when its DNA-binding domain (human residues
94-292) is at least 90% aligned and at least 50% identical. Clades come from NCBI taxonomy lineages.
Writes results/orthologs_res214.tsv, clade_res214.tsv, extra_res214.tsv, mustelid_codon214.tsv, numbers_01.json.
"""
import collections
import glob
import json
import os
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

HERE = Path(__file__).resolve().parent
DL = Path(os.environ.get("BB_DATA", HERE.parents[1] / "data")) / "tp53-h214q"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
POS = list(range(209, 220))
OUT = {}

# ---------------------------------------------------------------- inputs
genes = pd.read_csv(HERE / "ortholog_genes.tsv", sep="\t", dtype=str)
rep = {}
for line in open(DL / "orth" / "ncbi_dataset" / "data" / "data_report.jsonl"):
    d = json.loads(line)
    rep[d["geneId"]] = dict(tax_id=d["taxId"], taxname=d.get("taxname", ""), common=d.get("commonName", ""),
                            symbol=d.get("symbol", ""))
if set(rep) != set(genes.gene_id):
    raise SystemExit("gene package does not match ortholog_genes.tsv")
tax = {}
for f in sorted(glob.glob(str(DL / "orth" / "taxonomy_*.json"))):
    for r in json.load(open(f))["reports"]:
        t = r["taxonomy"]
        cl = t.get("classification", {})
        tax[str(t["tax_id"])] = dict(parents=set(t.get("parents", [])) | {t["tax_id"]},
                                     order=cl.get("order", {}).get("name", ""),
                                     family=cl.get("family", {}).get("name", ""))
missing = [g for g, m in rep.items() if m["tax_id"] not in tax]
if missing:
    raise SystemExit(f"no taxonomy report for {len(missing)} genes")

recs = list(SeqIO.parse(DL / "orth" / "ncbi_dataset" / "data" / "protein.faa", "fasta"))
human = [r for r in recs if r.id == "NP_000537.3"][0]
H = str(human.seq)
assert H[213] == "H" and H[174] == "R", "human numbering check failed"

aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
aligner.mode = "global"
aligner.end_gap_score = 0


def map_pos(seq):
    aln = aligner.align(H, seq)[0]
    hmap = {}
    for (hs, he), (ts, te) in zip(*aln.aligned):
        for k in range(he - hs):
            hmap[hs + k] = seq[ts + k]
    dbd = range(93, 292)
    ident = sum(1 for i in dbd if hmap.get(i) == H[i]) / len(dbd)
    cov = sum(1 for i in dbd if i in hmap) / len(dbd)
    return {p: hmap.get(p - 1, "-") for p in POS}, ident, cov, aln.score


# clade by NCBI taxonomy id, checked in this order
CLADES = [("Mustelidae", 9655), ("Eutheria", 9347), ("Marsupialia", 9263), ("Monotremata", 9255),
          ("Testudines", 8459), ("Aves", 8782), ("Crocodylia", 1294634), ("Lepidosauria", 8504), ("Amphibia", 8292),
          ("Actinopterygii", 7898), ("Coelacanthiformes", 118072), ("Chondrichthyes", 7777),
          ("Cyclostomata", 1476529)]


def clade_of(parents):
    for name, tid in CLADES:
        if tid in parents:
            return name
    return "other"


bygene = collections.defaultdict(list)
for r in recs:
    m = re.search(r"\[GeneID=(\d+)\]", r.description)
    if m:
        bygene[m.group(1)].append(r)
rows = []
for gid in sorted(bygene, key=int):
    best = None
    for r in sorted(bygene[gid], key=lambda x: x.id):
        mp, ident, cov, sc = map_pos(str(r.seq))
        if best is None or sc > best[3]:
            best = (r.id, mp, ident, sc, cov)
    md = rep[gid]
    t = tax[md["tax_id"]]
    rows.append(dict(gene_id=gid, protein=best[0], taxname=md["taxname"], common=md["common"],
                     clade=clade_of(t["parents"]), order=t["order"], family=t["family"], res214=best[1][214],
                     window209_219="".join(best[1][p] for p in POS), dbd_identity=round(best[2], 3),
                     dbd_cov=round(best[4], 3)))
B = pd.DataFrame(rows).sort_values(["clade", "taxname", "gene_id"]).reset_index(drop=True)
B["qc"] = (B.dbd_identity >= 0.5) & (B.dbd_cov >= 0.9)
B.to_csv(RES / "orthologs_res214.tsv", sep="\t", index=False)
OUT["n_ortholog_genes"] = int(len(B))
OUT["n_ortholog_genes_qc"] = int(B.qc.sum())
OUT["n_without_protein"] = int(len(genes) - len(B))

qc = B[B.qc]
tab = qc.groupby(["clade", "res214"]).size().unstack(fill_value=0)
tab["n"] = tab.sum(axis=1)
tab.to_csv(RES / "clade_res214.tsv", sep="\t")
print(tab.to_string(), flush=True)
for clade, r in tab.iterrows():
    OUT[f"clade_{clade}_n"] = int(r.n)
    for aa in ("H", "Q"):
        OUT[f"clade_{clade}_{aa}"] = int(r.get(aa, 0))
OUT["clade_Actinopterygii_other"] = int(tab.loc["Actinopterygii", "n"] - tab.loc["Actinopterygii", ["H", "Q"]].sum())
OUT["clade_Actinopterygii_Q_pct"] = 100 * OUT["clade_Actinopterygii_Q"] / OUT["clade_Actinopterygii_n"]
eu = qc[qc.clade.isin(["Eutheria", "Mustelidae"])]
OUT["eutheria_all_n"] = int(len(eu))
OUT["eutheria_all_H"] = int((eu.res214 == "H").sum())
OUT["eutheria_non_H_all_mustelid"] = int(((eu.res214 != "H") == (eu.clade == "Mustelidae")).all())
mono = B[B.clade == "Monotremata"]
OUT["monotremata_n_any_qc"] = int(len(mono))
OUT["monotremata_Q_any_qc"] = int((mono.res214 == "Q").sum())
# other carnivores than mustelids
carn = qc[(qc.order == "Carnivora") & (qc.clade != "Mustelidae")]
OUT["carnivora_non_mustelid_n"] = int(len(carn))
OUT["carnivora_non_mustelid_H"] = int((carn.res214 == "H").sum())
mus = qc[qc.clade == "Mustelidae"]
human_win = "".join(H[p - 1] for p in POS)
OUT["human_window"] = human_win
OUT["mustelid_window_identical_except_214"] = int(
    sum(1 for w in mus.window209_219 if w[:5] + w[6:] == human_win[:5] + human_win[6:]))
OUT["mustelid_species"] = sorted(mus.taxname)

# ---------------------------------------------------------------- extra proteins
ex = []
for r in SeqIO.parse(DL / "seq" / "extra.faa", "fasta"):
    mp, ident, cov, sc = map_pos(str(r.seq))
    ex.append(dict(protein=r.id, description=r.description.split(" ", 1)[1], res214=mp[214],
                   window209_219="".join(mp[p] for p in POS), dbd_identity=round(ident, 3), dbd_cov=round(cov, 3)))
ex = pd.DataFrame(ex)
ex.to_csv(RES / "extra_res214.tsv", sep="\t", index=False)
print(ex.to_string(), flush=True)
for _, r in ex.iterrows():
    OUT[f"extra_{r.protein}_res214"] = r.res214

# ---------------------------------------------------------------- raw mustelid codon (six-frame search)
pat = re.compile(r"[A-Z]{2}T[A-Z]R([A-Z])SV[A-Z]VP")
mc = []
for name in ("human", "ferret", "badger", "lutra", "seaotter"):
    rec = next(SeqIO.parse(DL / "seq" / f"{name}.fna", "fasta"))
    s = rec.seq.upper()
    hits = []
    for strand, seq in (("+", s), ("-", s.reverse_complement())):
        for fr in range(3):
            sub = seq[fr:]
            sub = sub[: len(sub) // 3 * 3]
            aa = str(sub.translate())
            for m in pat.finditer(aa):
                nt0 = fr + 3 * m.start(1)
                hits.append(dict(segment=name, accession=rec.id, strand=strand, frame=fr, peptide=m.group(0),
                                 res214=m.group(1), codon=str(seq[nt0: nt0 + 3])))
    if len(hits) != 1:
        raise SystemExit(f"{name}: expected one motif hit, found {len(hits)}")
    mc += hits
mc = pd.DataFrame(mc)
mc.to_csv(RES / "mustelid_codon214.tsv", sep="\t", index=False)
print(mc.to_string(), flush=True)
mm = mc[mc.segment != "human"]
OUT["n_raw_mustelid_assemblies"] = int(len(mm))
OUT["n_raw_mustelid_CAG"] = int((mm.codon == "CAG").sum())
OUT["human_codon214"] = mc.loc[mc.segment == "human", "codon"].iloc[0]
OUT["raw_mustelid_peptides"] = sorted(set(mm.peptide))

(RES / "numbers_01.json").write_text(json.dumps(OUT, indent=1, sort_keys=True, default=str) + "\n")
print(json.dumps(OUT, indent=1, default=str))
