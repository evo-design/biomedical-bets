"""Score F11 at its syntenic position next to KLKB1 in each of the 16 genome assemblies.

Reads DATA/wild-mammal-knockouts/f11_bats/miniprot/<label>/region.tsv and region.gff (relaxed miniprot alignments of the four
query proteins to the KLKB1 region) and writes

  results/f11_locus.tsv       one row per genome: the KLKB1 alignment, the best syntenic F11 alignment for each query
                              (coverage of the query, identity, frameshifts, in-frame stops, distance from KLKB1), the
                              N bases near KLKB1, and the call
  results/f11_alignments.tsv  every F11 and KLKB1 alignment in the regions (for the record)

Rules:
  KLKB1 locus   the best-scoring alignment of the P. discolor KLKB1 query in the region.
  F11 copy      an alignment of either F11 query that overlaps the KLKB1 alignment by less than 20% of the shorter
                span and lies within 30 kb of it (F11 sits about 6 kb from KLKB1 in leaf-nosed bats).
  intact        an F11 copy of either query covering at least 90% of the query with no frameshift and no in-frame
                stop codon.
  remnant       F11 copies exist, none intact.
  intact_both   the best F11 copy of each query is intact on its own.
  not found     no F11 copy; n_near counts N bases within 50 kb of KLKB1, so that an assembly gap there is visible.
"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

MP = DATA / "wild-mammal-knockouts" / "f11_bats" / "miniprot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
NEAR = 30_000
GAPWIN = 50_000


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
            cur = dict(q=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], ts=int(f[8]), te=int(f[9]),
                       ms=int(tags.get("ms", 0)), fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)))
        elif "\tmRNA\t" in line and cur is not None:
            m = re.search(r"Rank=(\d+);Identity=([0-9.]+)", line)
            cur["rank"] = int(m.group(1))
            cur["ident"] = float(m.group(2))
            cur["cov"] = round((cur["qe"] - cur["qs"]) / cur["qlen"], 3)
            alns.append(cur)
            cur = None
    return alns


def overlap(a, b):
    o = max(0, min(a["te"], b["te"]) - max(a["ts"], b["ts"]))
    return o / max(1, min(a["te"] - a["ts"], b["te"] - b["ts"]))


def dist(a, k):
    if a["ts"] >= k["te"]:
        return a["ts"] - k["te"]
    if a["te"] <= k["ts"]:
        return a["te"] - k["ts"]
    return 0


genomes = []
with open(HERE / "genomes.tsv") as fh:
    for line in fh:
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        genomes.append(dict(label=f[0], group=f[1], family=f[2], accession=f[3]))

# is the assembly (any version) or the species among the TOGA bat assemblies?
toga = list(csv.DictReader(open(RES / "toga_calls.tsv"), delimiter="\t"))
toga_acc = {r["accession"].split(".")[0] for r in toga}
toga_sp = {r["species"] for r in toga}

rows, allrows = [], []
for g in genomes:
    d = MP / g["label"]
    reg = next(csv.DictReader(open(d / "region.tsv"), delimiter="\t"))
    seq = "".join(l.strip() for l in open(d / "region.fa") if not l.startswith(">")).upper()
    alns = parse(d / "region.gff")
    if not alns:
        raise SystemExit(f"no alignments in {d / 'region.gff'}")
    for a in alns:
        allrows.append(dict(label=g["label"], **{k: a[k] for k in ["q", "rank", "ts", "te", "strand", "qs", "qe", "qlen",
                                                                  "cov", "ident", "fs", "st", "ms"]}))
    ks = [a for a in alns if a["q"] == "KLKB1_phydis"]
    if not ks:
        raise SystemExit(f"no KLKB1 alignment in the region of {g['label']}")
    k = max(ks, key=lambda a: (a["ms"], -a["ts"]))
    a0 = max(0, k["ts"] - GAPWIN)
    a1 = min(len(seq), k["te"] + GAPWIN)
    species = " ".join(g["label"].split("_")[:2])
    row = dict(label=g["label"], group=g["group"], family=g["family"], accession=g["accession"],
               assembly_in_toga=int(g["accession"].split(".")[0] in toga_acc), species_in_toga=int(species in toga_sp),
               contig=reg["contig"], region_len=int(reg["region_len"]), region_n=int(reg["n_bases"]),
               near_len=a1 - a0, n_near=seq[a0:a1].count("N"),
               klkb1_cov=k["cov"], klkb1_ident=k["ident"], klkb1_fs=k["fs"], klkb1_st=k["st"])
    copies = []
    for q in ["F11_phydis", "F11_h"]:
        c = [a for a in alns if a["q"] == q and overlap(a, k) < 0.2 and abs(dist(a, k)) <= NEAR]
        b = max(c, key=lambda a: (a["ms"], -a["ts"])) if c else None
        copies += c
        for f in ["cov", "ident", "fs", "st"]:
            row[f"{q}_{f}"] = b[f] if b else ""
        row[f"{q}_dist"] = dist(b, k) if b else ""
        row[f"{q}_qs"] = b["qs"] if b else ""
        row[f"{q}_qe"] = b["qe"] if b else ""
    if not copies:
        call = "not found"
    elif any(a["cov"] >= 0.9 and a["fs"] == 0 and a["st"] == 0 for a in copies):
        call = "intact"
    else:
        call = "remnant"
    row["call"] = call
    # intact with each query separately (an assembly error can break one alignment but not the other)
    row["intact_both"] = int(all(row[f"{q}_cov"] != "" and row[f"{q}_cov"] >= 0.9 and row[f"{q}_fs"] == 0 and
                                 row[f"{q}_st"] == 0 for q in ["F11_phydis", "F11_h"]))
    rows.append(row)

cols = list(rows[0].keys())
with open(RES / "f11_locus.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
allrows.sort(key=lambda r: (r["label"], r["q"], r["ts"], r["te"]))
with open(RES / "f11_alignments.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(allrows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(allrows)
for r in rows:
    print(r["label"], r["group"], r["call"], r["F11_phydis_cov"], r["F11_phydis_fs"], r["F11_phydis_st"],
          r["F11_h_cov"], r["F11_h_fs"], r["F11_h_st"], "N near", r["n_near"], "region", r["region_len"])
