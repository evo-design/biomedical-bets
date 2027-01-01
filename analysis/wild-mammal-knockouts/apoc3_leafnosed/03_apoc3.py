"""Read APOC3 at the codon homologous to human Arg19 in each of the 13 genome assemblies, and check the neighboring
APOA1 gene as a positive control.

Reads DATA/wild-mammal-knockouts/apoc3_leafnosed/miniprot/<label>/{region.fa, region.tsv, region.gff} (relaxed miniprot alignments of
the nine query proteins to the apolipoprotein cluster) and writes

  results/apoc3_reads.tsv     one row per genome (columns below)
  results/apoc3_models.tsv    the spliced translation of the best alignment of each APOC3 query
  results/apoa1.tsv           the best APOA1 alignment per genome (coverage, identity, frameshifts, stops)

How the codon is read. In mammals the first coding exon of APOC3 ends one base into codon 19 (human numbering), just
after the codons for ...Leu-Ala-Ser-Xaa (human ...LASA, bats ...LASV or ...LASA); the other two bases of codon 19 start
the next coding exon. For each genome:
  1. Take the best alignment (miniprot score) of the P. discolor APOC3 query, or of the Myotis myotis query if it
     scores higher, and its coding exons in transcript order.
  2. If the first coding exon starts at the first residue of the query (an ATG), translate the genome from that ATG
     and find "AS" within residues 10 to 20; the base after the next codon is the codon-19 base ("split base"), and the
     two bases after it are the canonical splice donor (normally GT).
  3. The first two bases of the second coding exon complete codon 19: split base + those two bases is the codon made
     by canonical splicing (CGA, arginine, or TGA, stop).
  4. Rescue check: an in-frame GT donor 33 bases further on would add 11 codons and replace the junction codon; record
     whether that donor exists and whether the 11 codons and the new junction codon are free of stops.
  5. Count stop codons inside the spliced translation of the best model (any stop before its last codon).
"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

MP = DATA / "wild-mammal-knockouts" / "apoc3_leafnosed" / "miniprot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
STOPS = {"TAA", "TAG", "TGA"}
B = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
COMP = str.maketrans("ACGTN", "TGCAN")


def tr(nt):
    return "".join(CODE.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def rc(s):
    return s.translate(COMP)[::-1]


def parse(gff):
    """miniprot GFF -> list of alignments with their CDS features."""
    alns, cur, by_id = [], None, {}
    for line in open(gff):
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")
            tags = {}
            for t in f[13:]:
                p = t.split(":")
                if len(p) >= 3:
                    tags[p[0]] = p[2]
            cur = dict(q=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], ts=int(f[8]), te=int(f[9]),
                       ms=int(tags.get("ms", 0)), fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)), cds=[])
            continue
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        if f[2] == "mRNA" and cur is not None:
            m = re.search(r"ID=([^;]+);Rank=(\d+);Identity=([0-9.]+)", f[8])
            cur.update(id=m.group(1), rank=int(m.group(2)), ident=float(m.group(3)))
            cur["cov"] = round((cur["qe"] - cur["qs"]) / cur["qlen"], 3)
            by_id[cur["id"]] = cur
            alns.append(cur)
            cur = None
        elif f[2] == "CDS":
            pid = re.search(r"Parent=([^;]+)", f[8]).group(1)
            tq = re.search(r"Target=\S+ (\d+) (\d+)", f[8])
            by_id[pid]["cds"].append((int(f[3]), int(f[4]), int(tq.group(1)), int(tq.group(2))))
    return alns


genomes = []
for line in open(HERE / "genomes.tsv"):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    genomes.append(dict(label=f[0], group=f[1], family=f[2], accession=f[3], note=f[5]))

rows, models, apoa1 = [], [], []
for g in genomes:
    d = MP / g["label"]
    seq = "".join(l.strip() for l in open(d / "region.fa") if not l.startswith(">")).upper()
    alns = parse(d / "region.gff")
    # APOA1 control: best alignment of any APOA1 query
    a1 = [a for a in alns if a["q"].startswith("APOA1_")]
    if not a1:
        raise SystemExit(f"no APOA1 alignment for {g['label']}")
    b1 = max(a1, key=lambda a: (a["ms"], a["q"]))
    apoa1.append(dict(label=g["label"], group=g["group"], query=b1["q"], cov=b1["cov"], ident=b1["ident"], fs=b1["fs"],
                      st=b1["st"], intact=int(b1["cov"] >= 0.9 and b1["fs"] == 0 and b1["st"] == 0)))
    # APOC3 models of each query (spliced translation of the best alignment)
    for q in ["APOC3_phydis", "APOC3_myomyo", "APOC3_h"]:
        c = [a for a in alns if a["q"] == q]
        if not c:
            models.append(dict(label=g["label"], query=q, exons=0, qs=-1, qe=-1, ident="", translation=""))
            continue
        b = max(c, key=lambda a: (a["ms"], -a["ts"]))
        cds = sorted(b["cds"], key=lambda x: x[0], reverse=(b["strand"] == "-"))
        nt = "".join(seq[s - 1:e] if b["strand"] == "+" else rc(seq[s - 1:e]) for s, e, _, _ in cds)
        models.append(dict(label=g["label"], query=q, exons=len(cds), qs=b["qs"] + 1, qe=b["qe"], ident=b["ident"],
                           translation=tr(nt)))
    cand = [a for a in alns if a["q"] in ("APOC3_phydis", "APOC3_myomyo")]
    if not cand:
        raise SystemExit(f"no APOC3 alignment for {g['label']}")
    b = max(cand, key=lambda a: (a["ms"], a["q"]))
    cds = sorted(b["cds"], key=lambda x: x[0], reverse=(b["strand"] == "-"))
    nt = "".join(seq[s - 1:e] if b["strand"] == "+" else rc(seq[s - 1:e]) for s, e, _, _ in cds)
    prot = tr(nt)
    row = dict(label=g["label"], group=g["group"], family=g["family"], note=g["note"], query=b["q"], model_ident=b["ident"],
               model_cov=b["cov"], model_exons=len(cds), internal_stops=prot[:-1].count("*"), first_exon=0,
               start_codon="", split_base="", donor="", acceptor2="", spliced_codon="", spliced_aa="", plus33_donor="",
               readthrough_stop_free="", exon1_aa="")
    s1, e1, q1, _ = cds[0]
    if q1 == 1:
        row["first_exon"] = 1
        # genomic sequence from the ATG onward, in transcript orientation
        if b["strand"] == "+":
            gtx = seq[s1 - 1:s1 - 1 + 200]
        else:
            gtx = rc(seq[max(0, e1 - 200):e1])
        row["start_codon"] = gtx[:3]
        aa = tr(gtx[:90])
        hits = [m.start() for m in re.finditer("(?=AS)", aa) if 9 <= m.start() <= 19]
        if len(hits) != 1:
            raise SystemExit(f"{g['label']}: expected one AS motif in residues 10-20, found {hits} in {aa[:30]}")
        k = 3 * (hits[0] + 3)          # 0-based position of the codon-19 base in gtx
        row["exon1_aa"] = aa[:hits[0] + 3]
        row["split_base"] = gtx[k]
        row["donor"] = gtx[k + 1:k + 3]
        s2, e2, _, _ = cds[1]
        acc = seq[s2 - 1:s2 + 1] if b["strand"] == "+" else rc(seq[e2 - 2:e2])
        row["acceptor2"] = acc
        row["spliced_codon"] = gtx[k] + acc
        row["spliced_aa"] = CODE.get(gtx[k] + acc, "X")
        row["plus33_donor"] = gtx[k + 34:k + 36]
        through = [gtx[k + 3 * i:k + 3 * i + 3] for i in range(11)] + [gtx[k + 33] + acc]
        row["readthrough_stop_free"] = int(not any(c in STOPS for c in through))
    rows.append(row)


def write(name, rs):
    with open(RES / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rs[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rs)


write("apoc3_reads.tsv", rows)
write("apoc3_models.tsv", models)
write("apoa1.tsv", apoa1)
for r in rows:
    print({k: r[k] for k in ["label", "query", "first_exon", "start_codon", "exon1_aa", "split_base", "donor",
                             "spliced_codon", "plus33_donor", "readthrough_stop_free", "internal_stops"]})
for r in apoa1:
    print(r)
