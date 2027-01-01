"""Locate Tnni3k, score whole-genome matches, and read short genomic windows.

The genomic strand in miniprot's ATN records retains bases that shift
the frame. Reading those bases directly tests a different question from
counting the stops left after the aligner restores the frame.
"""
from pathlib import Path
import re
import sys

import pandas as pd
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA

WORK = DATA / "wild-mammal-knockouts" / HERE.name
RESULTS = HERE / "results"
QUERIES = ("mouse", "human")
MIN_SPAN = .90
# Mouse intervals include a split residue on the left. All windows are exploratory.
WINDOWS = [(50, 78), (471, 489), (555, 589)]
N_CODONS = 9


def read_hits(label):
    """Read PAF scores and coordinates, retaining every hit and its GFF block."""
    path = WORK / "alignments" / (label + ".gff")
    for block in path.read_text().split("##PAF\t")[1:]:
        lines = block.splitlines()
        fields = lines[0].split("\t")
        query, size, left, right, strand, contig, _, start, end = fields[:9]
        tags = dict((t.split(":", 2)[0], t.split(":", 2)[2]) for t in fields[12:])
        span = (int(right) - int(left)) / int(size)
        shifts, stops = int(tags.get("fs", 0)), int(tags.get("st", 0))
        record = dict(label=label, query=query, length=int(size), first=int(left) + 1,
                      last=int(right), span=span, contig=contig, strand=strand,
                      start=int(start) + 1, end=int(end), score=int(tags["AS"]),
                      shifts=shifts, stops=stops,
                      intact=(span > MIN_SPAN and shifts == stops == 0))
        yield record, lines[1:]


def read_segments(hit, lines):
    """Use upper-case bases in coding order. Omit alignment gaps and introns."""
    atn = next(s.split("\t")[1] for s in lines if s.startswith("##ATN\t"))
    bases = re.findall("[ACGTN]+", atn.replace("-", ""))
    cds = [s.split("\t") for s in lines if "\tCDS\t" in s]
    assert len(cds) == len(bases)
    for row, dna in zip(cds, bases):
        attrs = dict(field.split("=", 1) for field in row[8].split(";") if field)
        query, first, last = attrs["Target"].split()
        yield dict(label=hit["label"], query=query, contig=row[0], strand=row[6],
                   start=int(row[3]), end=int(row[4]), phase=int(row[7]),
                   first=int(first), last=int(last), shifts=int(attrs.get("Frameshift", 0)),
                   stops=int(attrs.get("StopCodon", 0)), dna=dna)


def interval(anchor, neighbor):
    """Offsets in bases from the 5' end of the kinase alignment."""
    if anchor["contig"] != neighbor["contig"]:
        return None, None
    if anchor["strand"] == "+":
        return neighbor["start"] - anchor["start"], neighbor["end"] - anchor["start"]
    return anchor["end"] - neighbor["end"], anchor["end"] - neighbor["start"]


def summarize(label, hits, best):
    mouse = best["mouse"]
    width = mouse["end"] - mouse["start"] + 1
    result = dict(label=label, contig=mouse["contig"], strand=mouse["strand"], width=width)
    for gene in ("FPGT", "ERICH3"):
        lo, hi = interval(mouse, best[gene])
        result[gene + "_start"], result[gene + "_end"] = lo, hi
    result["flanked"] = (result["FPGT_end"] is not None and result["FPGT_end"] < 0
                         and result["ERICH3_start"] is not None and result["ERICH3_start"] >= width)
    for query in QUERIES:
        h = best[query]
        result[query + "_overlap"] = (h["contig"] == mouse["contig"] and h["strand"] == mouse["strand"]
                                      and h["start"] <= mouse["end"] and h["end"] >= mouse["start"])
        for field in ("first", "last", "length", "span", "shifts", "stops"):
            result[query + "_" + field] = h[field]
        result[query + "_clean"] = sum(x["intact"] for x in hits if x["query"] == query)
    return result


def local_translation(segments, protein, panel):
    """Read short, ungapped pieces of genomic DNA, starting in the mouse phase."""
    rows = []
    for left, right in WINDOWS:
        part = segments[(segments["first"] == left) & (segments["last"] == right)]
        mouse = part.loc["Mus_musculus"]
        for label, row in part.iterrows():
            if label != mouse.name and panel.loc[label, "group"] not in ("spiny mouse", "repeat assembly"):
                continue
            assert row.end - row.start + 1 == len(row.dna)
            assert row.phase == mouse.phase
            dna = row.dna[mouse.phase:mouse.phase + 3*N_CODONS]
            assert len(dna) == 3*N_CODONS and "N" not in dna
            aa = str(Seq(dna).translate())
            if label == mouse.name:
                assert protein[left:left + N_CODONS] == aa
            rows.append(dict(label=label, split_residue=left, phase=mouse.phase,
                             first_bases=dna, triplets=" ".join(re.findall("...", dna)),
                             translation=aa, stop=aa.find("*") + 1))
    return pd.DataFrame(rows)


def main():
    panel = pd.read_table(HERE / "assemblies.tsv", index_col=0).rename_axis("label")
    hits, segments, summary = [], [], []
    for label in panel.index:
        pairs = list(read_hits(label))
        records = [h for h, _ in pairs]
        hits.extend(records)
        best = {}
        for h, lines in sorted(pairs, key=lambda pair: -pair[0]["score"]):
            if h["query"] in best:
                continue
            best[h["query"]] = h
            if h["query"] == "mouse":
                segments.extend(read_segments(h, lines))
        summary.append(summarize(label, records, best))

    summary = panel[["species", "group", "accession"]].join(pd.DataFrame(summary).set_index("label"))
    segments = pd.DataFrame(segments).set_index("label")
    protein = (WORK / "queries.fa").read_text().split(">mouse\n")[1].splitlines()[0]
    windows = local_translation(segments, protein, panel)
    RESULTS.mkdir(exist_ok=True)
    for name, table in [("hits", pd.DataFrame(hits)), ("loci", summary.reset_index()),
                        ("segments", segments.reset_index()), ("windows", windows)]:
        table.to_csv(RESULTS / (name + ".tsv"), sep="\t", float_format="%.7g", index=False)


if __name__ == "__main__":
    main()
