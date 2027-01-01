"""Conserved gene order around human RNF113A and the two mouse copies, from MGI homology classes and their genome
coordinates (GRCh38 for human, GRCm39 for mouse), with GENCODE v44 for the human genes in the region that faces
Rnf113a2.

1. Human RNF113A: the genes within 100 kb, and where their mouse orthologues lie relative to Rnf113a1 and Rnf113a2.
   The gap between RNF113A and its head-to-head neighbour NDUFA1 is measured in both species.
2. Mouse Rnf113a2: the genes within 100 kb, the human chromosome band of their orthologues, the mouse gene that
   contains Rnf113a2, and the GENCODE v44 genes (all types, pseudogenes included) that overlap the human orthologue of
   that host gene. GENCODE v44 locations of all RNF113 family genes are listed.

Writes results/synteny.tsv (genes in the four windows drawn in Figure 1A, with orthologue links) and
results/synteny_summary.tsv.
"""
import gzip
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "rnf113a-ortholog-pairing"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
W = 100_000

hom = pd.read_csv(DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hom.columns = [c.strip() for c in hom.columns]
cc = [c for c in hom.columns if c.startswith("Genome Coordinates")][0]
pat = re.compile(r"Chr(\w+):(\d+)-(\d+)\(([+-])\)")
p = hom[cc].map(lambda s: pat.match(str(s)))
hom = hom[p.notna()].copy()
p = p[p.notna()]
hom["chr"] = [m.group(1) for m in p]
hom["start"] = [int(m.group(2)) for m in p]
hom["end"] = [int(m.group(3)) for m in p]
hom["strand"] = [m.group(4) for m in p]
hom["band"] = hom["Genetic Location"].str.replace(r"^Chr\w+ ", "", regex=True)
hom["org"] = hom["NCBI Taxon ID"].map({"9606": "human", "10090": "mouse"})
hom = hom[hom.org.notna()].copy()
G = hom.drop_duplicates(["org", "Symbol"]).set_index(["org", "Symbol"])
summ, rows = [], []


def add_s(measure, value):
    summ.append(dict(measure=measure, value=value))
    print(f"{measure}: {value}", flush=True)


def partners(org, sym):
    keys = set(hom[(hom.org == org) & (hom.Symbol == sym)]["DB Class Key"])
    other = "mouse" if org == "human" else "human"
    return hom[(hom.org == other) & hom["DB Class Key"].isin(keys)].drop_duplicates("Symbol")


def genes_in(org, chrom, lo, hi):
    sub = hom[(hom.org == org) & (hom.chr == chrom) & (hom.end >= lo) & (hom.start <= hi)]
    return sub.drop_duplicates("Symbol").sort_values("start")


def record(track, org, sub, focus):
    for g in sub.itertuples():
        pp = partners(org, g.Symbol)
        rows.append(dict(track=track, org=org, symbol=g.Symbol, chr=g.chr, start=g.start, end=g.end, strand=g.strand,
                         band=g.band if org == "human" else "", focus=g.Symbol == focus,
                         partners=";".join(pp.Symbol), partner_loc=";".join(f"{x.chr}:{x.start}" for x in pp.itertuples())))


# ---------------------------------------------------------------- 1. RNF113A on human Xq24 and mouse X
rA = G.loc[("human", "RNF113A")]
r1 = G.loc[("mouse", "Rnf113a1")]
r2 = G.loc[("mouse", "Rnf113a2")]
add_s("human_RNF113A", f"chr{rA.chr}:{rA.start}-{rA.end} ({rA.band})")
add_s("mouse_Rnf113a1", f"chr{r1.chr}:{r1.start}-{r1.end}")
add_s("mouse_Rnf113a2", f"chr{r2.chr}:{r2.start}-{r2.end}")
subA = genes_in("human", rA.chr, rA.start - W, rA.end + W)
nbA = [s for s in subA.Symbol if s != "RNF113A"]
add_s("human_neighbours_100kb", ",".join(nbA))
add_s("human_neighbours_n", len(nbA))
locs = pd.concat([partners("human", s) for s in nbA])
on_x = locs[locs.chr == r1.chr]
add_s("neighbour_orthologues_on_mouse_chr_of_Rnf113a1", f"{on_x.Symbol.nunique()} of {len(nbA)}")
add_s("neighbour_orthologues_max_kb_from_Rnf113a1",
      round(max((on_x.start - r1.start).abs().max(), (on_x.end - r1.start).abs().max()) / 1000))
add_s("neighbour_orthologues_on_mouse_chr_of_Rnf113a2", int((locs.chr == r2.chr).sum()))
nd_h, nd_m = G.loc[("human", "NDUFA1")], G.loc[("mouse", "Ndufa1")]
add_s("human_RNF113A_NDUFA1_gap_bp", int(nd_h.start - rA.end - 1) if nd_h.start > rA.end else int(rA.start - nd_h.end - 1))
add_s("human_RNF113A_NDUFA1_strands", f"{rA.strand}/{nd_h.strand}")
add_s("mouse_Rnf113a1_Ndufa1_gap_bp", int(r1.start - nd_m.end - 1) if r1.start > nd_m.end else int(nd_m.start - r1.end - 1))
add_s("mouse_Rnf113a1_Ndufa1_strands", f"{r1.strand}/{nd_m.strand}")
# mouse X window: span of Rnf113a1 and the orthologues of the human neighbours
lo1 = int(min(on_x.start.min(), r1.start))
hi1 = int(max(on_x.end.max(), r1.end))
sub1 = genes_in("mouse", r1.chr, lo1, hi1)

# ---------------------------------------------------------------- 2. Rnf113a2 on mouse chr12 and human 14q24.3
sub2 = genes_in("mouse", r2.chr, r2.start - W, r2.end + W)
nb2 = [s for s in sub2.Symbol if s != "Rnf113a2"]
hl = pd.concat([partners("mouse", s) for s in nb2])
add_s("mouse_Rnf113a2_neighbours_100kb", ",".join(nb2))
add_s("mouse_Rnf113a2_neighbours_n", len(nb2))
add_s("human_location_of_their_orthologues", ";".join(f"{c} {b}: {n}" for (c, b), n in
                                                     hl.groupby(["chr", "band"]).Symbol.nunique().items()))
host = sub2[(sub2.Symbol != "Rnf113a2") & (sub2.start <= r2.start) & (sub2.end >= r2.end)]
add_s("mouse_gene_containing_Rnf113a2", ",".join(host.Symbol))
hh = partners("mouse", host.Symbol.iloc[0]).iloc[0]
add_s("human_orthologue_of_host", f"{hh.Symbol} chr{hh.chr}:{hh.start}-{hh.end} ({hh.band})")
lo2 = int(hl[hl.chr == hh.chr].start.min())
hi2 = int(hl[hl.chr == hh.chr].end.max())
sub14 = genes_in("human", hh.chr, lo2, hi2)

gen = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t", 9)
        if x[2] != "gene":
            continue
        name = re.search(r'gene_name "([^"]+)"', x[8]).group(1)
        gtype = re.search(r'gene_type "([^"]+)"', x[8]).group(1)
        gen.append((x[0], int(x[3]), int(x[4]), x[6], name, gtype))
gen = pd.DataFrame(gen, columns=["chr", "start", "end", "strand", "name", "type"])
fam = gen[gen.name.str.match(r"RNF113")]
add_s("gencode_RNF113_genes", ";".join(f"{x.name} {x.chr}:{x.start} {x.type}" for x in fam.itertuples()))
hg = gen[(gen.chr == f"chr{hh.chr}") & (gen.end >= hh.start) & (gen.start <= hh.end)]
add_s(f"gencode_genes_overlapping_{hh.Symbol}", ";".join(f"{x.name} ({x.type})" for x in hg.itertuples()))
add_s(f"gencode_RNF113_genes_within_{hh.Symbol}", int(hg.name.str.match(r"RNF113").sum()))

record("human X", "human", subA, "RNF113A")
record("mouse X", "mouse", sub1, "Rnf113a1")
record("mouse 12", "mouse", sub2, "Rnf113a2")
record(f"human {hh.chr}", "human", sub14, "")
pd.DataFrame(rows).to_csv(RES / "synteny.tsv", sep="\t", index=False)
pd.DataFrame(summ).to_csv(RES / "synteny_summary.tsv", sep="\t", index=False)
print(pd.DataFrame(rows)[["track", "symbol", "chr", "start", "end", "strand", "partners", "partner_loc"]].to_string(index=False))
