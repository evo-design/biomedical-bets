"""Find every RHOQ-like locus in the human, bonobo, orangutan, and mouse genomes, and test which library guides
against RHOQ can also cut the human copies.

1. The RHOQ MANE Select mRNA (GENCODE v44, ENST00000238738) is aligned to each genome with minimap2 (splice preset,
   secondary alignments kept). Alignments that cover at least 15% of the mRNA are kept; a spliced alignment is the
   parent gene, an unspliced one is a processed copy (retrocopy).
2. Human copies are annotated with the GENCODE v44 genes they overlap and, for processed copies inside a
   protein-coding gene, with their exon or intron position in that gene's MANE Select transcript.
3. Every RHOQ guide in the DepMap Avana, KY (Cas9), and Humagne (enhanced AsCas12a, two guides per construct)
   libraries is compared with the parent locus and each human copy (plus 40 nt on each side). For Cas9, a copy is
   counted as cuttable when a site has at most 2 mismatches and an NGG PAM. For Cas12a, the site needs a PAM of the
   enhanced AsCas12a set (TTTV, TTYN, VTTV, TRTV) and at most one mismatch outside the six-nucleotide seed.
4. For context, every NGG protospacer in the RHOQ coding sequence is checked against the three copies.

Writes results/copies.tsv, results/guide_sites.tsv, results/guide_copy_summary.tsv, results/cds_census.tsv, and the
minimap2 PAF files under results/paf/.
"""
import gzip
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
from pyfaidx import Fasta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "rhoq-retrocopy-guides"
RES = HERE / "results"
(RES / "paf").mkdir(parents=True, exist_ok=True)
MINIMAP2 = os.environ.get("MINIMAP2", "minimap2")
THREADS = os.environ.get("SLURM_CPUS_PER_TASK", "4")
TX = "ENST00000238738"

GENOMES = {
    "human": (PUBLIC / "hg38" / "hg38.fa", None),
    "bonobo": (DL / "genomes" / "bonobo_mPanPan1.fna.gz", DL / "genomes" / "bonobo_mPanPan1_assembly_report.txt"),
    "orangutan": (DL / "genomes" / "orangutan_mPonAbe1.fna.gz", DL / "genomes" / "orangutan_mPonAbe1_assembly_report.txt"),
    "mouse": (DL / "genomes" / "mouse_GRCm39.fna", DL / "genomes" / "mouse_GRCm39_assembly_report.txt"),
}


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


# ---------------------------------------------------------------- query mRNA
seq, cds = None, None
with gzip.open(PUBLIC / "raw" / "gencode_v44_transcripts.fa.gz", "rt") as f:
    keep = False
    buf = []
    for line in f:
        if line.startswith(">"):
            if keep:
                break
            keep = line[1:].startswith(TX + ".")
            if keep:
                hdr = line[1:].strip().split("|")
                cdsf = [h for h in hdr if h.startswith("CDS:")]
                if cdsf:
                    a, b = cdsf[0][4:].split("-")
                    cds = (int(a), int(b))
        elif keep:
            buf.append(line.strip())
    seq = "".join(buf).upper()
assert seq, "RHOQ MANE transcript not found in GENCODE v44 transcripts"
qfa = RES / "paf" / "rhoq_mrna.fa"
qfa.write_text(f">RHOQ_{TX}\n{seq}\n")
print(f"RHOQ mRNA {len(seq)} nt; CDS {cds}", flush=True)
if cds is None:
    # the GENCODE transcript FASTA has no CDS coordinates; take them from the GTF
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        ex, cd = [], []
        strand = None
        for line in f:
            if TX not in line:
                continue
            p = line.split("\t")
            if p[2] == "exon":
                ex.append((int(p[3]), int(p[4])))
                strand = p[6]
            elif p[2] == "CDS":
                cd.append((int(p[3]), int(p[4])))
    ex.sort()
    # transcript coordinate of each genomic CDS base (plus strand gene)
    assert strand == "+", strand
    pos, tpos = {}, 0
    for s_, e_ in ex:
        for g in range(s_, e_ + 1):
            tpos += 1
            pos[g] = tpos
    cds = (min(pos[a] for a, b in cd), max(pos[b] for a, b in cd) + 3)  # include the stop codon
    print(f"CDS from GTF: {cds}", flush=True)


# ---------------------------------------------------------------- minimap2
def chrom_names(report):
    if report is None:
        return {}
    m = {}
    for line in open(report):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) > 6 and p[6].startswith("NC_"):
            m[p[6]] = p[0] if p[9] in ("na", "") else p[9]
    return m


rows = []
for sp, (fa, report) in GENOMES.items():
    paf = RES / "paf" / f"{sp}.paf"
    if not paf.exists() or paf.stat().st_size == 0:
        with open(paf, "w") as fo:
            subprocess.run([MINIMAP2, "-x", "splice", "-t", THREADS, "-N", "30", "-p", "0.05", "--secondary=yes",
                            "-c", "--cs", str(fa), str(qfa)], stdout=fo, stderr=subprocess.DEVNULL, check=True)
    names = chrom_names(report)
    for line in open(paf):
        p = line.rstrip("\n").split("\t")
        qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
        cs = [x for x in p[12:] if x.startswith("cs:Z:")]
        cov = (qe - qs) / qlen
        if cov < 0.15:
            continue
        rows.append(dict(species=sp, chrom=p[5], chrom_name=names.get(p[5], p[5]), start=int(p[7]), end=int(p[8]),
                         strand=p[4], q_start=qs, q_end=qe, query_cov=round(cov, 4),
                         identity=round(int(p[9]) / int(p[10]), 4), spliced=bool(cs and "~" in cs[0])))
C = pd.DataFrame(rows).sort_values(["species", "spliced", "chrom", "start"], ascending=[True, False, True, True])
C["kind"] = C.spliced.map({True: "parent gene", False: "processed copy"})

# GENCODE genes overlapping human loci, and the exons of their MANE Select transcripts
genes, mane = [], []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[0] not in ("chr2", "chr14") or p[2] not in ("gene", "exon"):
            continue
        nm = p[8].split('gene_name "')[1].split('"')[0]
        gt = p[8].split('gene_type "')[1].split('"')[0]
        if p[2] == "gene":
            genes.append((p[0], int(p[3]), int(p[4]), nm, gt))
        elif 'tag "MANE_Select"' in p[8]:
            tid = p[8].split('transcript_id "')[1].split('"')[0].split(".")[0]
            mane.append((nm, tid, p[6], int(p[3]), int(p[4])))
G = pd.DataFrame(genes, columns=["chrom", "start", "end", "name", "type"])
M = pd.DataFrame(mane, columns=["name", "tx", "strand", "start", "end"])


def mane_position(name, start, end):
    """Where [start, end] lies in the gene's MANE Select transcript: exon k, intron k (transcript order), or outside."""
    ex = M[M.name == name]
    if ex.empty:
        return ""
    tx, strand = ex.tx.iloc[0], ex.strand.iloc[0]
    ex = ex.sort_values("start", ascending=(strand == "+")).reset_index(drop=True)
    hit = [i + 1 for i, e in ex.iterrows() if e.start <= end and e.end >= start]
    if hit:
        return f"{name} {tx} exon {','.join(map(str, hit))}"
    for i in range(len(ex) - 1):
        lo, hi = sorted([ex.end[i], ex.start[i + 1]]) if strand == "+" else sorted([ex.end[i + 1], ex.start[i]])
        if lo < start and end < hi:
            return f"{name} {tx} intron {i + 1}"
    return f"{name} {tx} outside"


ann, pos = [], []
for _, r in C.iterrows():
    if r.species != "human":
        ann.append("")
        pos.append("")
        continue
    o = G[(G.chrom == r.chrom) & (G.start <= r.end) & (G.end >= r.start)]
    o = o[o.name.str.startswith("RHOQ") | o.type.eq("protein_coding")]
    ann.append(";".join(sorted(f"{n} ({t})" for n, t in zip(o.name, o.type))))
    host = o[o.type.eq("protein_coding") & ~o.name.str.startswith("RHOQ")] if not r.spliced else o.iloc[0:0]
    pos.append(";".join(mane_position(n, r.start + 1, r.end) for n in sorted(host.name)))   # PAF start is 0-based
C["gencode_overlap"] = ann
C["host_mane_position"] = pos   # processed copies only: position inside protein-coding host genes (MANE Select)
C.to_csv(RES / "copies.tsv", sep="\t", index=False)
print(C.to_string(index=False), flush=True)

# ---------------------------------------------------------------- guides against the human loci
hg = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
H = C[C.species == "human"].reset_index(drop=True)
loci = {}
for _, r in H.iterrows():
    if r.spliced:
        name = "RHOQ"
    elif r.chrom == "chr14":
        name = "copy_chr14"
    else:
        name = f"copy_chr2_{r.start / 1e6:.2f}Mb"
    loci[name] = (r.chrom, max(0, r.start - 40), r.end + 40)
print("human loci:", loci, flush=True)
LSEQ = {k: hg[c][s:e] for k, (c, s, e) in loci.items()}

guides = []
for lib, enz in (("Avana", "Cas9"), ("KY", "Cas9"), ("Humagne", "Cas12a")):
    gm = pd.read_csv(DL / "depmap" / f"{lib}GuideMap.csv")
    sub = gm[gm.Gene.astype(str).str.startswith("RHOQ (")].drop_duplicates("sgRNA")
    for _, r in sub.iterrows():
        construct = r.sgRNA
        guides.append(dict(library=lib, enzyme=enz, construct=construct, guide=r.sgRNA, n_alignments=r.nAlignments))
        if lib == "Humagne":
            guides.append(dict(library=lib, enzyme=enz, construct=construct, guide=r.sgRNA2, n_alignments=r.nAlignments))

CAS12_PAM = lambda f: len(f) == 4 and ((f[:3] == "TTT" and f[3] in "ACG") or (f[:2] == "TT" and f[2] in "CT") or
                                     (f[0] in "ACG" and f[1:3] == "TT" and f[3] in "ACG") or
                                     (f[0] == "T" and f[1] in "AG" and f[2] == "T" and f[3] in "ACG"))


def best_site(g, s, enz):
    """Best site of guide g in sequence s (both strands): returns dict for the best PAM-competent site and the best
    site with any PAM (fewest mismatches)."""
    L = len(g)
    best_pam, best_any = None, None
    for strand, t in (("+", s), ("-", rc(s))):
        for i in range(4, len(t) - L - 3):
            site = t[i:i + L]
            mm = [j + 1 for j in range(L) if g[j] != site[j]]
            if len(mm) > 4:
                continue
            if enz == "Cas9":
                pam = t[i + L:i + L + 3]
                ok = pam[1:] == "GG"
                comp = ok and len(mm) <= 2
            else:
                pam = t[i - 4:i]
                ok = CAS12_PAM(pam)
                comp = ok and (len(mm) == 0 or (len(mm) == 1 and mm[0] > 6))
            rec = dict(n_mm=len(mm), mm_pos=",".join(map(str, mm)), pam=pam, pam_ok=ok, competent=comp, strand=strand)
            if best_any is None or len(mm) < best_any["n_mm"]:
                best_any = rec
            if ok and (best_pam is None or len(mm) < best_pam["n_mm"]):
                best_pam = rec
    return best_pam, best_any


site_rows = []
for gd in guides:
    for lname, s in LSEQ.items():
        bp, ba = best_site(gd["guide"], s, gd["enzyme"])
        rec = dict(gd, locus=lname)
        for tag, b in (("pam", bp), ("any", ba)):
            for k in ("n_mm", "mm_pos", "pam", "competent"):
                rec[f"{tag}_{k}"] = (b or {}).get(k, "")
        rec["cuts"] = bool(bp and bp["competent"])
        site_rows.append(rec)
S = pd.DataFrame(site_rows)
S.to_csv(RES / "guide_sites.tsv", sep="\t", index=False)
copies = [k for k in LSEQ if k != "RHOQ"]
summ = (S[S.locus.isin(copies)].groupby(["library", "construct", "guide"], sort=False)
        .agg(copies_cut=("cuts", "sum"), n_alignments=("n_alignments", "first")).reset_index())
cons = summ.groupby(["library", "construct"], sort=False).copies_cut.max().rename("construct_copies_cut")
summ = summ.merge(cons, on=["library", "construct"])
summ.to_csv(RES / "guide_copy_summary.tsv", sep="\t", index=False)
print(S[S.locus.isin(copies)][["library", "guide", "locus", "pam_n_mm", "pam_mm_pos", "pam_pam", "cuts", "any_n_mm",
                                "any_mm_pos", "any_pam"]].to_string(index=False), flush=True)
print(summ.to_string(index=False), flush=True)

# ---------------------------------------------------------------- coding-sequence census
cseq = seq[cds[0] - 1:cds[1]]
parent = LSEQ["RHOQ"] + "|" + rc(LSEQ["RHOQ"])
census = []
for strand, t in (("+", cseq), ("-", rc(cseq))):
    for i in range(0, len(t) - 22):
        if t[i + 21:i + 23] != "GG":
            continue
        proto = t[i:i + 20]
        if t[i:i + 23] not in parent:  # skip protospacers that span an exon junction
            continue
        n1 = n2 = 0
        for c in copies:
            bp, _ = best_site(proto, LSEQ[c], "Cas9")
            if bp:
                n1 += bp["n_mm"] <= 1
                n2 += bp["n_mm"] <= 2
        census.append(dict(strand=strand, protospacer=proto, copies_le1mm=n1, copies_le2mm=n2))
Z = pd.DataFrame(census)
Z.to_csv(RES / "cds_census.tsv", sep="\t", index=False)
print(f"CDS {len(cseq)} nt: {len(Z)} NGG protospacers; with >=1 copy at <=2 mm + NGG: {(Z.copies_le2mm > 0).sum()}; "
      f"all three copies: {(Z.copies_le2mm == 3).sum()}", flush=True)
