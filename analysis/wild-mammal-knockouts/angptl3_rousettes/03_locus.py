"""Score ANGPTL3 inside its host gene DOCK7, and ANGPTL8 genome-wide, in each of the five fruit bat assemblies.

Reads DATA/wild-mammal-knockouts/angptl3_rousettes/miniprot/<label>/{gw.gff, region.fa, region.tsv, region.gff} and writes

  results/locus.tsv        one row per genome: the DOCK7 and USP1 alignments (locus controls), the N bases in the
                           DOCK7 region, the best ANGPTL3 alignment inside the DOCK7 interval for each ANGPTL3 query
                           (coverage of the query, identity, frameshifts, in-frame stops), the best genome-wide ANGPTL8
                           alignment for each ANGPTL8 query, and the calls
  results/alignments.tsv   every alignment in the DOCK7 regions (for the record)

Rules:
  DOCK7 locus   best-scoring alignment of the human DOCK7 query in the region (relaxed settings).
  ANGPTL3 copy  an alignment of either ANGPTL3 query that lies inside the DOCK7 alignment interval.
  intact        a copy covering at least 90% of its query with no frameshift and no in-frame stop codon.
  remnant       copies exist, none intact.
  not found     no copy inside DOCK7.
ANGPTL8 is called the same way from the genome-wide alignments, taking the best-scoring alignment of each query.
gw_angptl3_on_angptl4 records whether the best genome-wide alignment of the human ANGPTL3 query overlaps that of the
human ANGPTL4 query (the closest paralog), as expected when no ANGPTL3 is left to find.
"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

MP = DATA / "wild-mammal-knockouts" / "angptl3_rousettes" / "miniprot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)


def parse(gff):
    alns, cur = [], None
    for line in open(gff):
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")
            tags = {}
            for t in f[13:]:
                p = t.split(":")
                if len(p) >= 3:
                    tags[p[0]] = p[2]
            cur = dict(q=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], ctg=f[6], ts=int(f[8]),
                       te=int(f[9]), ms=int(tags.get("ms", 0)), fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)))
        elif "\tmRNA\t" in line and cur is not None:
            m = re.search(r"Rank=(\d+);Identity=([0-9.]+)", line)
            cur["rank"] = int(m.group(1))
            cur["ident"] = float(m.group(2))
            cur["cov"] = round((cur["qe"] - cur["qs"]) / cur["qlen"], 3)
            alns.append(cur)
            cur = None
    return alns


def best(alns, q):
    c = [a for a in alns if a["q"] == q]
    return max(c, key=lambda a: (a["ms"], a["ctg"], -a["ts"])) if c else None


def call(copies):
    if not copies:
        return "not found"
    if any(a["cov"] >= 0.9 and a["fs"] == 0 and a["st"] == 0 for a in copies):
        return "intact"
    return "remnant"


genomes = []
for line in open(HERE / "genomes.tsv"):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    genomes.append(dict(label=f[0], group=f[1], accession=f[3]))

rows, allrows = [], []
for g in genomes:
    d = MP / g["label"]
    reg = next(csv.DictReader(open(d / "region.tsv"), delimiter="\t"))
    gw = parse(d / "gw.gff")
    alns = parse(d / "region.gff")
    if not alns:
        raise SystemExit(f"no alignments in {d / 'region.gff'}")
    for a in alns:
        allrows.append(dict(label=g["label"], **{k: a[k] for k in ["q", "rank", "ts", "te", "strand", "qs", "qe", "qlen",
                                                                  "cov", "ident", "fs", "st", "ms"]}))
    k = best(alns, "DOCK7_h")
    if k is None:
        raise SystemExit(f"no DOCK7 alignment in the region of {g['label']}")
    u = best(alns, "USP1_h")
    row = dict(label=g["label"], group=g["group"], accession=g["accession"], contig=reg["contig"],
               region_len=int(reg["region_len"]), region_n=int(reg["n_bases"]),
               dock7_cov=k["cov"], dock7_ident=k["ident"], dock7_fs=k["fs"], dock7_st=k["st"],
               dock7_span=k["te"] - k["ts"],
               usp1_cov=u["cov"] if u else "", usp1_ident=u["ident"] if u else "")
    # where does the human ANGPTL3 query land genome-wide, and is that ANGPTL4's locus?
    a4 = best(gw, "ANGPTL4_h")
    a3 = best(gw, "ANGPTL3_h")
    row["gw_angptl3_on_angptl4"] = int(bool(a3 and a4 and a3["ctg"] == a4["ctg"] and
                                            min(a3["te"], a4["te"]) > max(a3["ts"], a4["ts"])))
    copies = []
    for q in ["ANGPTL3_ptealecto", "ANGPTL3_h"]:
        c = [a for a in alns if a["q"] == q and a["ts"] >= k["ts"] and a["te"] <= k["te"]]
        b = max(c, key=lambda a: (a["ms"], -a["ts"])) if c else None
        copies += c
        for f in ["cov", "ident", "fs", "st", "qs", "qe"]:
            row[f"{q}_{f}"] = b[f] if b else ""
    row["ANGPTL3_call"] = call(copies)
    copies8 = []
    for q in ["ANGPTL8_ptealecto", "ANGPTL8_h"]:
        b = best(gw, q)
        if b:
            copies8.append(b)
        for f in ["cov", "ident", "fs", "st"]:
            row[f"{q}_{f}"] = b[f] if b else ""
    row["ANGPTL8_call"] = call(copies8)
    rows.append(row)

with open(RES / "locus.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
allrows.sort(key=lambda r: (r["label"], r["q"], r["ts"], r["te"]))
with open(RES / "alignments.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(allrows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(allrows)
for r in rows:
    print({k: r[k] for k in ["label", "dock7_cov", "dock7_ident", "region_n", "ANGPTL3_ptealecto_cov",
                             "ANGPTL3_ptealecto_fs", "ANGPTL3_ptealecto_st", "ANGPTL3_h_cov", "ANGPTL3_call",
                             "ANGPTL8_ptealecto_st", "ANGPTL8_h_st", "ANGPTL8_call"]})
