"""Read the TNFRSF14 locus directly in genome assemblies: pig (two assemblies), cattle, and bottlenose dolphin, with
human and horse as positive controls.

For each assembly in assemblies.tsv the RefSeq annotation (GFF3) gives the genes that flank human TNFRSF14 in GENCODE
(PANK4 and HES5 on one side, PRXL2B and MMEL1 on the other). The script checks that the four lie on one sequence in
the human order, takes the window between HES5 and PRXL2B, counts N bases in it, and lists every gene or pseudogene
annotated inside it. It then reads HVEM in the window in two ways:
  - protein: the human HVEM protein (UniProt Q92956) aligned with miniprot (--aln); the best alignment's coverage,
    identity, frameshift count, and in-frame stop count are kept (no alignment is also a result), and the coverage of
    a second run with relaxed seeding;
  - exons: each human coding exon of the MANE Select transcript (ENST00000355716) is searched with blastn (E <= 1e-3).
    Inside the best hit of each exon the script reads every insertion and deletion (a frameshift when its length is not
    a multiple of 3, unless indels within 30 nt restore the frame, which counts as compensated) and the codon aligned
    to each human codon (stops), so lesions are called only where the exon aligns.
Writes
  results/locus.tsv          one row per assembly: flanks, window, N count, annotated genes, protein-alignment summary,
                             exons found, frameshifts, and stops
  results/locus_exons.tsv    one row per assembly and human exon: blastn hit, indels, and stops
  results/locus_events.tsv   every indel and in-frame stop codon, with the human codon and exon
and writes the window and an extended locus (PANK4 to MMEL1, plus 5 kb) of each assembly to
DATA/cetartiodactyl-hvem-loss/loci/. Tools: miniprot 0.18 (MINIPROT) and BLAST+ blastn (BLASTN).
"""
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from Bio.Seq import Seq
from pyfaidx import Fasta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "cetartiodactyl-hvem-loss"
LOC = D / "loci"
LOC.mkdir(parents=True, exist_ok=True)
RES = HERE / "results"
RES.mkdir(exist_ok=True)
MINIPROT = os.environ.get("MINIPROT") or shutil.which("miniprot") or "miniprot"
BLASTN = os.environ.get("BLASTN") or shutil.which("blastn") or "blastn"
FLANKS = ["PANK4", "HES5", "PRXL2B", "MMEL1"]          # human order on chr1 (GENCODE v44)
ALIAS = {"FAM213B": "PRXL2B"}                           # former symbol, still used by the Sscrofa11.1 annotation
PAD = 5000
EVALUE = 1e-3
COMP = 30                                               # nt within which frameshifts may compensate each other
STOPS = ("TAA", "TAG", "TGA")


def readfa(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
        else:
            seq.append(line.strip())
    return name, "".join(seq).upper()


def rc(s):
    return str(Seq(s).reverse_complement())


# human HVEM: protein, CDS, and CDS exon lengths (Ensembl lookup of the MANE Select transcript)
_, PROT = readfa(D / "ref" / "Q92956.faa")
_, CDS = readfa(D / "ref" / "ENST00000355716_cds.fna")
lk = json.load(open(D / "ref" / "ENST00000355716_lookup.json"))
t0, t1 = lk["Translation"]["start"], lk["Translation"]["end"]
exlen = []
for e in sorted(lk["Exon"], key=lambda e: e["start"]):
    a, b = max(e["start"], t0), min(e["end"], t1)
    if b >= a:
        exlen.append(b - a + 1)
if sum(exlen) != len(CDS) or len(CDS) != 3 * (len(PROT) + 1):
    raise SystemExit(f"CDS {len(CDS)} nt, exons {sum(exlen)} nt, protein {len(PROT)} aa: inconsistent")
EXON_SEQ, bounds, acc = [], [], 0
for n in exlen:
    EXON_SEQ.append(CDS[acc:acc + n])
    bounds.append((acc, acc + n))
    acc += n


def gff_genes(path):
    """Gene and pseudogene features: name -> list of (seqid, start, end, strand, type, biotype)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("gene", "pseudogene"):
                continue
            at = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
            name = at.get("gene") or at.get("Name", "")
            name = ALIAS.get(name, name)
            out.setdefault(name, []).append((p[0], int(p[3]), int(p[4]), p[6], p[2], at.get("gene_biotype", "")))
    return out


def blocks(text):
    """PAF line plus its residue-alignment lines (##ATN, ##ATA, ##AAS, ##AQA)."""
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


qfa = LOC / "q_HVEM.faa"
qfa.write_text(f">HVEM_human\n{PROT}\n")
exfa = LOC / "q_HVEM_exons.fna"
exfa.write_text("".join(f">exon{i + 1}\n{s}\n" for i, s in enumerate(EXON_SEQ)))

rows, events, exrows = [], [], []
for a in csv.DictReader(open(HERE / "assemblies.tsv"), delimiter="\t"):
    lab, acc = a["label"], a["accession"]
    genes = gff_genes(D / "ncbi" / acc / "genomic.gff")
    fa = Fasta(str(D / "ncbi" / acc / "genomic.fna"), as_raw=True, sequence_always_upper=True)
    shared = set.intersection(*({x[0] for x in genes.get(g, [])} for g in FLANKS)) & set(fa.keys())
    if len(shared) > 1:                       # alternate loci and patches: keep the assembled chromosome
        shared = {x for x in shared if x.startswith("NC_")}
    if len(shared) != 1:
        raise SystemExit(f"{lab}: the four flanking genes share {len(shared)} sequences")
    seqid = shared.pop()
    fl = {}
    for g in FLANKS:
        locs = [x for x in genes[g] if x[0] == seqid]
        if len(locs) != 1:
            raise SystemExit(f"{lab}: {len(locs)} annotated copies of {g} on {seqid}")
        fl[g] = locs[0]
    mids = [(fl[g][1] + fl[g][2]) / 2 for g in FLANKS]
    if not (mids == sorted(mids) or mids == sorted(mids, reverse=True)):
        raise SystemExit(f"{lab}: flank order differs from human {mids}")
    h, p = fl["HES5"], fl["PRXL2B"]
    w0, w1 = (h[2] + 1, p[1] - 1) if h[2] < p[1] else (p[2] + 1, h[1] - 1)
    l0 = min(x[1] for x in fl.values()) - PAD
    l1 = max(x[2] for x in fl.values()) + PAD
    win = fa[seqid][w0 - 1:w1]
    (LOC / f"{lab}_window.fa").write_text(f">{lab}_window {seqid}:{w0}-{w1}\n{win}\n")
    (LOC / f"{lab}_locus.fa").write_text(f">{lab}_locus {seqid}:{l0}-{l1}\n{fa[seqid][l0 - 1:l1]}\n")
    n_n = win.count("N")
    gc = (win.count("G") + win.count("C")) / max(1, len(win) - n_n)
    annotated = sorted(f"{name}:{bt or typ}:{x}-{y}" for name, locs in genes.items()
                       for s, x, y, strand, typ, bt in locs if s == seqid and x <= w1 and y >= w0)

    # protein alignment
    aln = subprocess.run([MINIPROT, "-t1", "--aln", "-N", "3", "--outs=0.3", str(LOC / f"{lab}_window.fa"), str(qfa)],
                         capture_output=True, text=True, check=True).stdout
    (LOC / f"{lab}_window.aln").write_text(aln)
    bl = blocks(aln)
    if bl:
        pf = bl[0]["paf"]
        tags = {x[:2]: x[5:] for x in pf[12:] if x[2:5] in (":i:", ":Z:", ":f:")}
        mp = {"mp_qcov": round((int(pf[3]) - int(pf[2])) / len(PROT), 4),
              "mp_identity": round(int(pf[9]) / int(pf[10]), 4), "mp_fs": int(tags["fs"]), "mp_st": int(tags["st"])}
    else:
        mp = {"mp_qcov": 0, "mp_identity": "", "mp_fs": "", "mp_st": ""}
    # the same with relaxed seeding (short open reading frames indexed, two-seed chains, 5% of the query aligned)
    rel = subprocess.run([MINIPROT, "-t1", "-L", "10", "-n", "2", "--outc=0.05", "-N", "3", "--outs=0.3",
                          str(LOC / f"{lab}_window.fa"), str(qfa)], capture_output=True, text=True, check=True).stdout
    rel = [x.split("\t") for x in rel.splitlines() if x and not x.startswith("##")]
    mp["mp_relaxed_qcov"] = round((int(rel[0][3]) - int(rel[0][2])) / len(PROT), 4) if rel else 0

    # exons: best blastn hit of each human coding exon; indels and stop codons are read inside the hit only
    out = subprocess.run([BLASTN, "-task", "blastn", "-word_size", "7", "-evalue", str(EVALUE), "-dust", "no",
                          "-query", str(exfa), "-subject", str(LOC / f"{lab}_window.fa"),
                          "-outfmt", "6 qseqid qstart qend qlen pident sstart send evalue bitscore qseq sseq"],
                         capture_output=True, text=True, check=True).stdout
    best = {}
    for line in out.splitlines():
        q, qs_, qe_, ql, pid, ss, se, ev, bs, qseq, sseq = line.split("\t")
        if q not in best or float(bs) > best[q]["bits"]:
            best[q] = {"qs": int(qs_), "qe": int(qe_), "ql": int(ql), "pid": float(pid), "ss": int(ss), "se": int(se),
                       "ev": float(ev), "bits": float(bs), "qseq": qseq.upper(), "sseq": sseq.upper()}
    for i, ex in enumerate(EXON_SEQ):
        h_ = best.get(f"exon{i + 1}")
        rec = {"label": lab, "exon": i + 1, "exon_nt": len(ex), "found": int(h_ is not None), "identity": "",
               "exon_start_nt": "", "exon_end_nt": "", "covered": "", "evalue": "", "strand": "", "start": "", "end": "",
               "indels": "", "frameshifts": 0, "stops": ""}
        if h_:
            phase0 = bounds[i][0] % 3                 # position in its codon of the exon's first base
            cod0 = bounds[i][0] // 3 + 1              # human codon of the exon's first base

            def codon_of(qpos):                       # qpos: 0-based position in the exon
                return min(cod0 + (phase0 + qpos) // 3, len(PROT))

            qpos, gaps, colmap = h_["qs"] - 1, [], {}
            step = 1 if h_["ss"] <= h_["se"] else -1
            tpos = h_["ss"]                           # window position (1-based) of the next genome base
            k = 0
            qseq, sseq = h_["qseq"], h_["sseq"]
            while k < len(qseq):
                if qseq[k] == "-" or sseq[k] == "-":
                    kind = "+" if qseq[k] == "-" else "-"   # + bases inserted in the genome, - human bases missing
                    gpos = w0 + (tpos if kind == "+" else tpos - step) - 1   # genome base at or before the indel
                    n = 0
                    while k < len(qseq) and (qseq[k] == "-" if kind == "+" else sseq[k] == "-"):
                        if kind == "-":
                            qpos += 1
                        else:
                            tpos += step
                        n += 1
                        k += 1
                    gaps.append((kind, n, qpos if kind == "+" else qpos - n, gpos))
                    continue
                colmap[qpos] = (k, sseq[k])
                qpos += 1
                tpos += step
                k += 1
            # an indel whose length is not a multiple of 3 is a frameshift, unless it and the next indels within
            # COMP nt restore the frame (net length a multiple of 3): such runs are reported as compensated
            signed = [n if kd == "+" else -n for kd, n, _, _ in gaps]
            kinds = ["inframe_indel" if x % 3 == 0 else "frameshift" for x in signed]
            j = 0
            while j < len(gaps):
                if kinds[j] == "frameshift":
                    for m in range(j + 1, len(gaps)):
                        if gaps[m][2] - gaps[j][2] > COMP:
                            break
                        if sum(signed[j:m + 1]) % 3 == 0:
                            for x in range(j, m + 1):
                                kinds[x] = "compensated"
                            j = m
                            break
                j += 1
            fs, stops = 0, []
            for (kind, n, qp, gpos), typ in zip(gaps, kinds):
                c = codon_of(qp)
                fs += typ == "frameshift"
                events.append({"label": lab, "exon": i + 1, "type": typ, "human_codon": c, "human_aa": PROT[c - 1],
                               "change": f"{kind}{n}", "seqid": seqid, "genome_pos": gpos})
            for q0 in range((3 - phase0) % 3, len(ex) - 2, 3):          # whole human codons inside the hit
                if all(q0 + j in colmap for j in range(3)) and colmap[q0 + 2][0] - colmap[q0][0] == 2:
                    cod = "".join(colmap[q0 + j][1] for j in range(3))
                    c = codon_of(q0)
                    if cod in STOPS and cod0 + (phase0 + q0) // 3 <= len(PROT):
                        stops.append(c)
                        tp = h_["ss"] + step * (colmap[q0][0] - sum(1 for x in sseq[:colmap[q0][0]] if x == "-"))
                        events.append({"label": lab, "exon": i + 1, "type": "stop", "human_codon": c,
                                       "human_aa": PROT[c - 1], "change": cod, "seqid": seqid, "genome_pos": w0 + tp - 1})
            rec.update({"identity": h_["pid"], "exon_start_nt": h_["qs"], "exon_end_nt": h_["qe"],
                        "covered": round((h_["qe"] - h_["qs"] + 1) / h_["ql"], 4), "evalue": h_["ev"],
                        "strand": "+" if h_["ss"] <= h_["se"] else "-",
                        "start": w0 + min(h_["ss"], h_["se"]) - 1, "end": w0 + max(h_["ss"], h_["se"]) - 1,
                        "indels": ";".join(f"{kd}{n}@c{codon_of(qp)}" for kd, n, qp, _ in gaps),
                        "frameshifts": fs, "stops": ";".join(map(str, stops))})
        exrows.append(rec)

    mine = [x for x in exrows if x["label"] == lab]
    rows.append({"label": lab, "species": a["species"], "common_name": a["common_name"], "group": a["group"],
                 "accession": acc, "assembly_name": a["assembly_name"], "toga_assembly": a["toga_assembly"],
                 "seqid": seqid, **{f"{g}_start": fl[g][1] for g in FLANKS}, **{f"{g}_end": fl[g][2] for g in FLANKS},
                 **{f"{g}_strand": fl[g][3] for g in FLANKS}, "syntenic": 1,
                 "window_start": w0, "window_end": w1, "window_len": w1 - w0 + 1, "window_N": n_n,
                 "window_gc": round(gc, 4), "annotated_in_window": ";".join(annotated),
                 "TNFRSF14_annotated": int(any(x.startswith("TNFRSF14:") for x in annotated)),
                 "locus_start": l0, "locus_end": l1, **mp,
                 "exons_found": sum(x["found"] for x in mine),
                 "exons_missing": ";".join(str(x["exon"]) for x in mine if not x["found"]),
                 "frameshifts": sum(1 for e in events if e["label"] == lab and e["type"] == "frameshift"),
                 "stops": sum(1 for e in events if e["label"] == lab and e["type"] == "stop"),
                 "exon_strands": "".join(sorted({x["strand"] for x in mine if x["found"]}))})
    r = rows[-1]
    print(lab, seqid, w0, w1, "N", n_n, "| miniprot", mp, "| exons", r["exons_found"], "fs", r["frameshifts"],
          "stops", r["stops"], "| annotated", annotated)

for name, data in (("locus", rows), ("locus_exons", exrows), ("locus_events", events)):
    with open(RES / f"{name}.tsv", "w", newline="") as fo:
        cols = list(data[0]) if data else ["label", "exon", "type", "human_codon", "human_aa", "change", "seqid",
                                           "genome_pos"]
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)
