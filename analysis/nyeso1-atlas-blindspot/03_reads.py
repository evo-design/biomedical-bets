"""Step 3: read-level test in the authors' Cell Ranger alignments of the six adult testis runs (Guo et al. 2018).

For every read (query name) in the five windows, collect the studied genes (FEATURES) whose GENCODE v44 exons any of
its alignments overlap, and assign the read to a feature when all those genes belong to one feature (identical copies are merged, so
a read on CTAG1A or CTAG1B counts for NY-ESO-1). Reads touching two features (the segment CTAG1A/B share with CTAG2,
for example) are kept as 'shared'. Exons are indexed for the studied genes only; among the other GENCODE v44 genes, only
the antisense MAGEA4-AS1 has exons overlapping theirs. Its primary alignment (neither secondary nor supplementary)
gives the mapping quality; Cell Ranger counts a read only
when it is confidently and uniquely mapped (MAPQ 255). A molecule (UMI) is identified by run, cell barcode and UMI.

Writes
  results/reads_exon_overlaps.tsv  other GENCODE v44 genes with an exon overlapping an indexed exon (the run stops
                              unless MAGEA4-AS1 is the only one)
  results/reads_features.tsv  per run and feature: reads, molecules, cells, molecules and cells with a unique alignment
  results/reads_cells.tsv     per cell barcode (with the matching column of the authors' count matrix): molecules per
                              feature, all and unique
"""
import bisect
import collections
import gzip
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, FEATURES, GTF, RES, RUNS, gtf_records, write_tsv  # noqa: E402

GENES = [g for gs in FEATURES.values() for g in gs]
FEAT_OF = {g: f for f, gs in FEATURES.items() for g in gs}
EXONS = collections.defaultdict(set)
EXON_RECS = gtf_records(GENES, "exon")
if {r["chrom"] for r in EXON_RECS} != {"chrX"}:
    raise ValueError(f"studied genes expected on chrX only: {sorted({r['chrom'] for r in EXON_RECS})}")
for r in EXON_RECS:
    EXONS[r["gene"]].add((r["start"], r["end"]))
EXONS = {g: sorted(v) for g, v in EXONS.items()}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def blocks(pos, cigar):
    out, p = [], pos
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            out.append((p, p + n - 1))
            p += n
        elif op in "DN":
            p += n
    return out


FLAT = sorted((s, e, g) for g, ex in EXONS.items() for s, e in ex)
STARTS = [s for s, _, _ in FLAT]
MAXLEN = max(e - s for s, e, _ in FLAT)


def genes_hit(bl):
    """Genes with an exon overlapping any aligned block (blocks and exons are 1-based closed intervals)."""
    hit = set()
    for a, b in bl:
        i = bisect.bisect_left(STARTS, a - MAXLEN)
        while i < len(FLAT) and FLAT[i][0] <= b:
            s, e, g = FLAT[i]
            if a <= e:
                hit.add(g)
            i += 1
    return hit


# Other annotated genes whose exons overlap the indexed exons: reads on them would be counted for a studied gene.
overlaps = collections.defaultdict(set)
with gzip.open(GTF, "rt") as f:
    for line in f:
        if not line.startswith("chrX\t"):
            continue
        p = line.split("\t")
        if p[2] != "exon":
            continue
        name = re.search(r'gene_name "([^"]+)"', p[8])
        gtype = re.search(r'gene_type "([^"]+)"', p[8])
        if name is None or gtype is None:
            raise ValueError(f"exon record without gene_name or gene_type in {GTF}: {line[:200]}")
        if name.group(1) in FEAT_OF:
            continue
        hit = genes_hit([(int(p[3]), int(p[4]))])
        if hit:
            overlaps[(name.group(1), gtype.group(1))] |= hit
write_tsv(RES / "reads_exon_overlaps.tsv",
          [dict(other_gene=g, gene_type=t, indexed_genes=",".join(sorted(h))) for (g, t), h in sorted(overlaps.items())])
if {g for g, _ in overlaps} != {"MAGEA4-AS1"}:
    raise ValueError(f"other genes with exons overlapping the indexed exons: {sorted(overlaps)} (expected MAGEA4-AS1 only)")

feat_rows, cell_mol = [], collections.defaultdict(lambda: collections.defaultdict(set))
for run, (gsm, donor, rep) in RUNS.items():
    sam = DL / "sra" / f"{run}_regions.sam"
    reads = {}
    n_lines = 0
    with open(sam) as f:
        for line in f:
            if line[0] == "@":
                continue
            p = line.split("\t", 12)
            flag = int(p[1])
            if p[2] != "X" or p[5] == "*" or flag & 4:
                continue
            n_lines += 1
            r = reads.get(p[0])
            if r is None:
                r = reads[p[0]] = {"g": set(), "mq": None, "cb": None, "ub": None}
            r["g"] |= genes_hit(blocks(int(p[3]), p[5]))
            if not flag & 0x900:  # primary: neither secondary (0x100) nor supplementary (0x800)
                r["mq"] = int(p[4])
            tags = p[11].rstrip("\n").split("\t") + (p[12].rstrip("\n").split("\t") if len(p) > 12 else [])
            for t in tags:
                if t.startswith("CB:Z:"):
                    r["cb"] = t[5:]
                elif t.startswith("UB:Z:"):
                    r["ub"] = t[5:]
    if n_lines == 0:
        raise ValueError(f"{sam}: no aligned records")
    stats = collections.defaultdict(lambda: {"reads": 0, "reads_unique": 0, "mol": set(), "mol_unique": set()})
    for r in reads.values():
        if not r["g"]:
            continue
        feats = {FEAT_OF[g] for g in r["g"]}
        key = feats.pop() if len(feats) == 1 else "shared:" + "+".join(sorted({FEAT_OF[g] for g in r["g"]}))
        s = stats[key]
        s["reads"] += 1
        uniq = r["mq"] == 255
        s["reads_unique"] += int(uniq)
        if r["cb"] and r["ub"]:
            s["mol"].add((r["cb"], r["ub"]))
            if uniq:
                s["mol_unique"].add((r["cb"], r["ub"]))
            if not key.startswith("shared"):
                cell_mol[(run, r["cb"])][key].add(r["ub"])
                if uniq:
                    cell_mol[(run, r["cb"])][key + "|unique"].add(r["ub"])
    for key in sorted(stats):
        s = stats[key]
        feat_rows.append(dict(run=run, gsm=gsm, donor=donor, replicate=rep, feature=key, reads=s["reads"],
                              reads_unique=s["reads_unique"], molecules=len(s["mol"]),
                              molecules_unique=len(s["mol_unique"]), cells=len({c for c, _ in s["mol"]}),
                              cells_unique=len({c for c, _ in s["mol_unique"]})))
    print(run, n_lines, "alignments", len(reads), "reads", flush=True)
write_tsv(RES / "reads_features.tsv", feat_rows)

crow = []
for (run, cb) in sorted(cell_mol):
    gsm, donor, rep = RUNS[run]
    m = cell_mol[(run, cb)]
    r = dict(run=run, cell_barcode=cb, matrix_column=f"Donor{donor}-{cb.rsplit('-', 1)[0]}-{rep}")
    for f in FEATURES:
        r[f] = len(m.get(f, ()))
        r[f + "_unique"] = len(m.get(f + "|unique", ()))
    crow.append(r)
write_tsv(RES / "reads_cells.tsv", crow)
