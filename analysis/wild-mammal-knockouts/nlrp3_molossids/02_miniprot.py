"""Align the query proteins to each genome region with miniprot.

For each region in regions.tsv (the NLRP3 locus, including the neighboring gene ZNF496, and the NLRP12 locus in three
free-tailed bat assemblies and three other bats), runs `miniprot --aln -N 3 --outs=0.3` with the human and Myotis
myotis NLRP3 proteins and human ZNF496 (NLRP3 regions) or human NLRP12 (NLRP12 regions), keeps the best alignment of
each query, and records query coverage, identity (matching / aligned residues), frameshifts and in-frame stop codons
(miniprot fs and st tags), the human positions aligned to stop codons, and the aligned span in assembly coordinates.
Writes

  results/miniprot.tsv          one row per region and query
  DATA/wild-mammal-knockouts/nlrp3_molossids/miniprot/<label>_<gene>.aln   raw alignments

miniprot 0.18 is used (set MINIPROT to its path if it is not on PATH).
"""
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "nlrp3_molossids"
OUT = D / "miniprot"
OUT.mkdir(parents=True, exist_ok=True)
RES = HERE / "results"
MINIPROT = os.environ.get("MINIPROT") or shutil.which("miniprot") or "miniprot"
QUERIES = {"NLRP3": ["hs_NLRP3", "mm_NLRP3", "hs_ZNF496"], "NLRP12": ["hs_NLRP12"]}

ver = subprocess.run([MINIPROT, "--version"], capture_output=True, text=True, check=True).stdout.strip()
print("miniprot", ver)


def blocks(text):
    """PAF line plus its residue-alignment lines (##ATN, ##ATA, ##AAS, ##AQA; long alignments wrap over several)."""
    out, cur = [], None
    for line in text.splitlines():
        if not line.startswith("##"):
            p = line.split("\t")
            cur = {"paf": p} if len(p) >= 12 else None
            if cur:
                out.append(cur)
        elif cur is not None:
            tag, s = line.split("\t", 1)
            cur[tag[2:]] = cur.get(tag[2:], "") + s
    return out


chrom = {}
for c in csv.DictReader(open(D / "regions" / "contigs.tsv"), delimiter="\t"):
    m = re.search(r"chromosome (\w+)", c["title"])
    chrom[c["seq_accession"]] = m.group(1) if m else ""

rows = []
for r in csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"):
    key = f"{r['label']}_{r['gene']}"
    qfa = OUT / f"q_{r['gene']}.faa"
    with open(qfa, "w") as f:
        for q in QUERIES[r["gene"]]:
            f.write(open(D / "queries" / f"{q}.faa").read())
    aln = subprocess.run([MINIPROT, "-t1", "--aln", "-N", "3", "--outs=0.3", str(D / "regions" / f"{key}.fna"), str(qfa)],
                         capture_output=True, text=True, check=True).stdout
    (OUT / f"{key}.aln").write_text(aln)
    seen = set()
    off = int(r["start"]) - 1
    for b in blocks(aln):
        p = b["paf"]
        q = p[0]
        if q in seen:          # keep the best (first) alignment of each query
            continue
        seen.add(q)
        tags = {x[:2]: x[5:] for x in p[12:] if x[2:5] in (":i:", ":Z:", ":f:")}
        qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
        ata, aqa = b["ATA"], b["AQA"]
        pos, stop_pos = qs, []
        for i, c in enumerate(aqa):
            if c.isalpha() or c == "*":
                pos += 1
                if ata[i] == "*":
                    stop_pos.append(pos)
        rows.append({"label": r["label"], "species": r["species"], "common_name": r["common_name"], "group": r["group"],
                     "assembly": r["assembly"], "assembly_name": r["assembly_name"], "individual": r["individual"],
                     "region_gene": r["gene"], "seq_accession": r["seq_accession"],
                     "chromosome": chrom[r["seq_accession"]], "query": q, "qlen": qlen, "qstart": qs + 1, "qend": qe,
                     "qcov": round((qe - qs) / qlen, 4), "identity": round(int(p[9]) / int(p[10]), 4),
                     "fs": int(tags["fs"]), "st": int(tags["st"]), "stop_positions": ",".join(map(str, stop_pos)),
                     "strand": p[4], "tstart": off + int(p[7]) + 1, "tend": off + int(p[8])})
    for q in QUERIES[r["gene"]]:
        if q not in seen:
            raise SystemExit(f"{key}: no alignment for {q}")
    print(key, [(x["query"], x["fs"], x["st"], x["qcov"]) for x in rows
                if x["label"] == r["label"] and x["region_gene"] == r["gene"]])

cols = list(rows[0])
with open(RES / "miniprot.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(rows, key=lambda x: (x["region_gene"], x["group"], x["label"], x["query"])))
