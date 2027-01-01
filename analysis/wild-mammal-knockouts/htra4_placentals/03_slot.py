"""HTRA4 in the raw genome assemblies: the alignment of human HTRA4 at its conserved slot, with frameshifts and stops.

Reads DATA/wild-mammal-knockouts/htra4_placentals/miniprot/<label>.gff (miniprot --gff output with ##PAF lines) for every genome in
genomes.tsv. The slot is the region next to PLEKHA2 and TM2D2, which flank HTRA4 in humans: the HTRA4 alignment
chosen is the highest-scoring one within 60 kb of the best alignment of either flanking protein on the same sequence.
Sequence names of the form name:start-end (assemblies split into gap-free pieces) are converted to positions on the
parent sequence. Frameshifts come from the F and G operations of the alignment (cg tag) and premature stops from
stop codons in the cs tag, both in human protein coordinates. Also records where the genome-wide best HTRA4
alignment lies (the slot, the HTRA1 locus, or elsewhere). Writes results/miniprot_htra4.tsv.
"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

MP = DATA / "wild-mammal-knockouts" / "htra4_placentals" / "miniprot"
RES = HERE / "results"
MAXD = 60000
GENE = {"P83105": "HTRA4", "Q92743": "HTRA1", "P83110": "HTRA3", "O43464": "HTRA2", "Q9HB19": "PLEKHA2",
        "Q9BX73": "TM2D2", "Q13443": "ADAM9"}
SPLIT = re.compile(r"^(.+):(\d+)-(\d+)$")


def parse(gff):
    recs = []
    for line in open(gff):
        if line.startswith("##PAF"):
            p = line.rstrip("\n").split("\t")
            acc = p[1].split("|")[1] if "|" in p[1] else p[1]
            tags = {t[:2]: t[5:] for t in p[13:]}
            ctg, off = p[6], 0
            m = SPLIT.match(ctg)
            if m:
                ctg, off = m.group(1), int(m.group(2))
            recs.append(dict(q=GENE.get(acc, acc), qlen=int(p[2]), qs=int(p[3]), qe=int(p[4]), ctg=ctg,
                             ts=int(p[8]) + off, te=int(p[9]) + off, cg=tags.get("cg", ""), cs=tags.get("cs", ""),
                             ms=int(tags.get("ms", "0")), ident=None))
        elif "\tmRNA\t" in line and recs:
            m = re.search(r"Identity=([\d.]+)", line)
            if m:
                recs[-1]["ident"] = float(m.group(1))
    return recs


def lesions(r):
    # cg operations: M and I consume n query residues; G (frameshift match), U and V (phase-1 and phase-2 introns)
    # each consume one query residue; D, F, and N consume none.
    qpos, fs = r["qs"], []
    for n, op in re.findall(r"(\d+)([MIDFGNUV])", r["cg"]):
        n = int(n)
        if op in "MI":
            qpos += n
        elif op in "FG":
            fs.append(qpos + 1)
            if op == "G":
                qpos += 1
        elif op in "UV":
            qpos += 1
    if qpos != r["qe"]:
        raise SystemExit(f"cg walk ends at {qpos}, alignment ends at {r['qe']}")
    # cs tokens: ':n' identical residues, '*' plus one to three target bases and the query residue (one residue each;
    # shorter codons occur at frameshifts and split codons), '+' inserted query residues, '-' deleted target bases,
    # '~' introns.
    qpos, st = r["qs"], []
    for tok in re.findall(r"(:\d+|\*[acgtn]{1,3}[A-Z*]|\+[A-Z*]+|-[a-z]+|~[a-z]{2}\d+[a-z]{2})", r["cs"]):
        if tok[0] == ":":
            qpos += int(tok[1:])
        elif tok[0] == "*":
            qpos += 1
            if tok[1:-1] in ("taa", "tag", "tga"):
                st.append(qpos)
        elif tok[0] == "+":
            qpos += len(tok) - 1
    if qpos != r["qe"]:
        raise SystemExit(f"cs walk ends at {qpos}, alignment ends at {r['qe']}")
    return fs, st


def dist(a, b):
    return max(0, max(a["ts"], b["ts"]) - min(a["te"], b["te"]))


rows = []
for g in csv.reader((l for l in open(HERE / "genomes.tsv") if not l.startswith("#")), delimiter="\t"):
    label, group, fam = g[0], g[1], g[2]
    recs = parse(MP / f"{label}.gff")
    if not recs:
        raise SystemExit(f"{label}: no alignments in the miniprot output")
    best = {}
    for r in recs:
        if r["q"] not in best or r["ms"] > best[r["q"]]["ms"]:
            best[r["q"]] = r
    flanks = [best[f] for f in ("PLEKHA2", "TM2D2") if f in best]
    cands = [r for r in recs if r["q"] == "HTRA4" and any(f["ctg"] == r["ctg"] and dist(f, r) < MAXD for f in flanks)]
    row = {"genome": label, "group": group, "family": fam, "flanks_found": ",".join(f["q"] for f in flanks)}
    if cands:
        s = max(cands, key=lambda x: x["ms"])
        fs, st = lesions(s)
        row.update(slot_hit=1, contig=s["ctg"], start=s["ts"], end=s["te"], q_from=s["qs"] + 1, q_to=s["qe"], qlen=s["qlen"],
                   q_cov=round((s["qe"] - s["qs"]) / s["qlen"], 3), identity=s["ident"], n_frameshifts=len(fs),
                   frameshifts=",".join(map(str, fs)), n_stops=len(st), stops=",".join(map(str, st)))
    else:
        row.update(slot_hit=0)
        print(f"warning: {label}: no HTRA4 alignment within {MAXD} bp of PLEKHA2 or TM2D2", file=sys.stderr)
    b4 = best.get("HTRA4")
    where = "none"
    if b4 is not None:
        if cands and b4 is max(cands, key=lambda x: x["ms"]):
            where = "slot"
        elif "HTRA1" in best and best["HTRA1"]["ctg"] == b4["ctg"] and dist(best["HTRA1"], b4) == 0:
            where = "HTRA1 locus"
        else:
            where = "elsewhere"
    row.update(best_hit_at=where, best_hit_identity=b4["ident"] if b4 else "")
    rows.append(row)

cols = ["genome", "group", "family", "flanks_found", "slot_hit", "contig", "start", "end", "q_from", "q_to", "qlen", "q_cov",
        "identity", "n_frameshifts", "frameshifts", "n_stops", "stops", "best_hit_at", "best_hit_identity"]
with open(RES / "miniprot_htra4.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r["genome"], r.get("q_from"), r.get("q_to"), r.get("frameshifts"), r.get("stops"), r["best_hit_at"])
