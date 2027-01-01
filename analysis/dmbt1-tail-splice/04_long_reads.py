"""Classify long reads at the DMBT1 terminal-exon donor in human intestinal ENCODE data and a mouse cecum run.

Human: region slices (GRCh38 chr10:122540000-122700000) of 27 ENCODE long-read alignments from 26 intestinal
experiments; terminal coding exon 122643122-122643394, donor 122643395, tail-exon acceptor 122645052.
Mouse: one Oxford Nanopore cecum run (PRJNA1086456, SPF mouse 1) aligned to GRCm39 chr7:130600000-130760000;
exon 130721136-130721407, donor 130721408, tail acceptor 130722798, alternative exon 130722520-130722601.
Per alignment: primary reads covering at least 30 nt of the exon, then reads whose intron starts at the donor (+-3)
and ends before the tail acceptor (+-3) (tail join), via the alternative exon, from the donor to anywhere else, and
reads that continue unspliced at least 50 nt past the donor (read-through). Writes results/long_reads.tsv.
"""
import collections
import json

import pandas as pd
import pysam

from common import A, D, RES

P = dict(human=dict(contig="chr10", off=0, ex=(122643122, 122643394), donor=122643395, tacc=122645052, alt=None),
         mouse=dict(contig="chr7_130600000", off=130600000 - 1, ex=(130721136, 130721407), donor=130721408,
                    tacc=130722798, alt=(130722520, 130722601)))


def classify(bam, p):
    c = collections.Counter()
    with pysam.AlignmentFile(str(bam)) as f:
        lo, hi = p["ex"][0] - p["off"], p["ex"][1] - p["off"]
        for r in f.fetch(p["contig"], lo - 1, hi):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            blocks = [(a + 1 + p["off"], b + p["off"]) for a, b in r.get_blocks()]  # 1-based inclusive
            cov = sum(max(0, min(b, p["ex"][1]) - max(a, p["ex"][0]) + 1) for a, b in blocks)
            if cov < 30:
                continue
            c["exon_reads"] += 1
            introns = [(blocks[i][1] + 1, blocks[i + 1][0] - 1) for i in range(len(blocks) - 1)
                       if blocks[i + 1][0] - blocks[i][1] > 20]
            don = [x for x in introns if abs(x[0] - p["donor"]) <= 3]
            tail = [x for x in don if abs(x[1] - (p["tacc"] - 1)) <= 3]
            alt = [x for x in don if p["alt"] and abs(x[1] - (p["alt"][0] - 1)) <= 3]
            through = any(a <= p["donor"] - 5 and b >= p["donor"] + 50 for a, b in blocks)
            if tail:
                c["tail_join"] += 1
            elif alt:
                c["alt_exon_join"] += 1
            elif don:
                c["other_donor_splice"] += 1
            elif through:
                c["read_through"] += 1
            else:
                c["ends_near_donor"] += 1
    return c


exps = {g["accession"]: g for g in json.loads((D / "encode" / "lr_experiments.json").read_text())["@graph"]}
bams = pd.read_csv(A / "encode_bam_list.tsv", sep="\t")   # committed list of the 27 alignments (fetch_data.sh)
rows = []
for b in bams.itertuples(index=False):
    g = exps[b.experiment]
    summ = g["biosample_summary"]
    term = g["biosample_ontology"]["term_name"]
    group = ("cell line" if "tissue" not in summ else
             "adult colon" if " adult " in summ else
             "fetal large intestine" if term == "large intestine" else "fetal small intestine")
    c = classify(D / "encode_slices" / f"{b.experiment}_{b.file}.bam", P["human"])
    rows.append(dict(species="human", experiment=b.experiment, file=b.file, term=term, group=group, **c))
c = classify(D / "mouse_lr" / "CecumSPF1.bam", P["mouse"])
rows.append(dict(species="mouse", experiment="SRR28289091", file="CecumSPF1", term="cecum", group="mouse cecum", **c))
cols = ["exon_reads", "read_through", "ends_near_donor", "other_donor_splice", "alt_exon_join", "tail_join"]
out = pd.DataFrame(rows)
for k in cols:
    out[k] = out.get(k, 0)
out[cols] = out[cols].fillna(0).astype(int)
out = out[["species", "experiment", "file", "term", "group"] + cols]
out.to_csv(RES / "long_reads.tsv", sep="\t", index=False)
print(out.groupby("group")[cols].sum().to_string())
