"""Map the mouse Ubd region onto the Ubd locus of each genome and describe what is left of the coding sequence.

For each genome, the locus picked by 01_search.sbatch (best dc-megablast cluster of the 4.5 kb mouse Ubd region,
padded by 15 kb) is aligned again to the mouse region (BLAST+ dc-megablast, soft-masked repeats excluded from seeding),
and a colinear chain of hits on one strand is kept. From the chain:
  - coverage of the mouse exon-2 coding sequence (which holds 155 of the 162 codons);
  - where the exon-2 coding sequence is not covered, the deleted mouse segment between the last flank hit before it and
    the first flank hit after it, the distance between the two flank ends in the genome, and any N run between them
    (an assembly gap would show as N);
  - where it is covered, the mouse exon-2 coding sequence aligned on its own (blastn, word size 7) and walked base by
    base for insertions, deletions, and stop codons in the mouse reading frame; alignment gaps at most 12 aligned
    bases apart are merged into one indel event.

Inputs : DATA/wild-mammal-knockouts/ubd_spiny/search/<label>/locus.fa, dl/ensembl/*
Outputs: results/locus_hsps.tsv   chain hits per genome in mouse GRCm39 and genome coordinates
         results/locus_summary.tsv one row per genome
         results/remnant_lesions.tsv indels and stops in the exon-2 coding remnants
         results/ubd_structure.json mouse Ubd exons and coding start and end (from the Ensembl lookup)
"""
import json
import re
import subprocess
import tempfile

import pandas as pd

from common import REGION_FA, REGION_START, RES, SEARCH, assemblies, read_fasta, tool, ubd_structure

STOPS = {"TAA", "TAG", "TGA"}
FLANK_SLOP = 30   # a flank hit may reach this far into the coding sequence and still count as a flank
MERGE = 12        # alignment gaps at most this many aligned bases apart are merged into one indel event


def blast(task, query, subject, extra=()):
    cmd = [tool("blastn"), "-task", task, "-query", str(query), "-subject", str(subject), "-evalue", "1e-10",
           "-outfmt", "6 qstart qend sstart send pident length bitscore qseq sseq", *extra]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.splitlines()
    rows = []
    for line in out:
        qs, qe, ss, se, pid, ln, bit, qa, sa = line.split("\t")
        rows.append(dict(qs=int(qs), qe=int(qe), ss=int(ss), se=int(se), pid=float(pid), length=int(ln),
                         bit=float(bit), strand="+" if int(se) >= int(ss) else "-", qseq=qa, sseq=sa))
    return rows


def chain(hits):
    """Greedy colinear chain on the strand of the best hit: hits in decreasing bit score, each kept if its query
    and subject order agree with every kept hit and it overlaps none of them by more than 100 bases of query
    (neighboring local alignments often overlap a little at their ends)."""
    if not hits:
        return []
    hits = sorted(hits, key=lambda h: (-h["bit"], h["qs"]))
    strand = hits[0]["strand"]
    kept = []
    for h in hits:
        if h["strand"] != strand:
            continue
        ok = True
        hs = min(h["ss"], h["se"])
        for k in kept:
            if min(h["qe"], k["qe"]) - max(h["qs"], k["qs"]) > 100:
                ok = False
                break
            ks = min(k["ss"], k["se"])
            same_order = (h["qs"] < k["qs"]) == (hs < ks)
            if (strand == "+" and not same_order) or (strand == "-" and same_order):
                ok = False
                break
        if ok:
            kept.append(h)
    return sorted(kept, key=lambda h: h["qs"])


def covered(ch, a, b):
    """Fraction of mouse positions a..b (region coordinates) covered by the chain."""
    pos = set()
    for h in ch:
        pos.update(range(max(a, h["qs"]), min(b, h["qe"]) + 1))
    return len(pos) / (b - a + 1)


def walk(h, cds_codon0, cds_len):
    """Indels and stop codons of one alignment of the mouse exon-2 coding sequence (query) against a remnant.
    cds_codon0: codons before exon 2 (exon-1 coding part). Returns lesions and the per-codon target bases."""
    q = h["qs"] - 1          # 0-based position in the exon-2 coding sequence
    les, codons = [], {}
    i, qa, sa = 0, h["qseq"], h["sseq"]
    while i < len(qa):
        if qa[i] == "-" or sa[i] == "-":
            ins = qa[i] == "-"
            j = i
            while j < len(qa) and ((qa[j] == "-") if ins else (sa[j] == "-")):
                j += 1
            n = j - i
            codon = cds_codon0 + q // 3 + 1
            net = -n if ins else n
            if les and q - les[-1]["_qend"] <= MERGE:
                les[-1]["_net"] += net         # gaps a few bases apart are one event placed in pieces by the aligner
                les[-1]["_qend"] = q + (0 if ins else n)
            else:
                les.append(dict(codon=codon, _net=net, _qend=q + (0 if ins else n)))
            if not ins:
                q += n
            i = j
            continue
        c = cds_codon0 + q // 3 + 1
        codons.setdefault(c, []).append(sa[i].upper())
        q += 1
        i += 1
    for x in les:
        net = x.pop("_net")
        x.pop("_qend")
        x.update(kind="deletion" if net > 0 else "insertion", length=abs(net),
                 effect="frameshift" if net % 3 else "in-frame")
    last = cds_codon0 + cds_len // 3
    for c, nts in sorted(codons.items()):
        if len(nts) == 3 and "".join(nts) in STOPS and c < last:
            les.append(dict(kind="stop", length=0, codon=c, effect="premature stop in mouse frame"))
    return les


def main():
    RES.mkdir(exist_ok=True)
    st = ubd_structure()
    with open(RES / "ubd_structure.json", "w") as f:   # read by 05_numbers.py and 06_fig1.py
        json.dump(st, f, indent=1)
    (e1s, e1e), (e2s, e2e) = st["exons"]
    cds1 = e1e - st["cds_start"] + 1            # coding bases in exon 1
    assert cds1 % 3 == 0, "exon-2 coding sequence is expected to start in phase 0"
    cds2_s, cds2_e = e2s, st["cds_end"]         # exon-2 coding part, stop codon included
    region = read_fasta(REGION_FA)
    rseq = next(iter(region.values())).upper()
    r = lambda x: x - REGION_START + 1          # noqa: E731  GRCm39 -> region coordinate
    a = lambda x: x + REGION_START - 1          # noqa: E731  region -> GRCm39 coordinate
    cds2_seq = rseq[r(cds2_s) - 1:r(cds2_e)]
    cds_codon0 = cds1 // 3
    hsp_rows, summ, lesrows = [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        qfa = f"{tmp}/cds2.fa"
        open(qfa, "w").write(f">mouse_Ubd_exon2_CDS\n{cds2_seq}\n")
        for asm in assemblies():
            lab = asm["label"]
            fa = SEARCH / lab / "locus.fa"
            if not fa.exists():
                raise FileNotFoundError(fa)
            loc = read_fasta(fa)
            (name, seq), = loc.items()
            m = re.match(r"^(\S+):(\d+)-(\d+)$", name)
            contig, off = m.group(1), int(m.group(2)) - 1
            hits = blast("dc-megablast", REGION_FA, fa, ["-lcase_masking", "-dust", "yes"])
            ch = chain(hits)
            if not ch:
                raise RuntimeError(f"{lab}: no alignment of the mouse Ubd region to its locus")
            for h in ch:
                hsp_rows.append(dict(genome=lab, mouse_start=a(h["qs"]), mouse_end=a(h["qe"]), contig=contig,
                                     start=off + min(h["ss"], h["se"]), end=off + max(h["ss"], h["se"]),
                                     strand=h["strand"], pid=h["pid"], bit=h["bit"]))
            strand = ch[0]["strand"]
            cov2 = covered(ch, r(cds2_s), r(cds2_e))
            row = dict(genome=lab, species=asm["species"], group=asm["group"], contig=contig, strand=strand,
                       locus_start=off + min(min(h["ss"], h["se"]) for h in ch),
                       locus_end=off + max(max(h["ss"], h["se"]) for h in ch),
                       exon1_cov=round(covered(ch, r(e1s), r(e1e)), 3),
                       intron_cov=round(covered(ch, r(e1e + 1), r(e2s - 1)), 3),
                       cds2_cov=round(cov2, 3), utr3_cov=round(covered(ch, r(st["cds_end"] + 1), r(e2e)), 3))
            if cov2 < 0.1:
                left = [h for h in ch if h["qe"] <= r(cds2_s) + FLANK_SLOP]
                right = [h for h in ch if h["qs"] >= r(cds2_e) - FLANK_SLOP]
                if not left or not right:
                    raise RuntimeError(f"{lab}: coding sequence missing but a flank is not aligned")
                L = max(left, key=lambda h: h["qe"])
                R = min(right, key=lambda h: h["qs"])
                tl, tr = L["se"], R["ss"]          # subject coordinates of the two flank ends
                gap = abs(tr - tl)                  # distance between the two flank ends in the genome
                lo, hi = sorted((tl, tr))
                between = seq[lo:hi - 1]
                row.update(del_mouse_start=a(L["qe"] + 1), del_mouse_end=a(R["qs"] - 1),
                           del_len=R["qs"] - L["qe"] - 1, flank_left=off + tl, flank_right=off + tr,
                           genome_gap=gap, n_between=between.upper().count("N"),
                           n_in_locus=seq.upper().count("N"))
            else:
                al = blast("blastn", qfa, fa, ["-word_size", "7", "-dust", "no"])
                al = [h for h in al if h["strand"] == strand]
                if not al:
                    raise RuntimeError(f"{lab}: exon-2 coding sequence covered by the region chain but not aligned")
                best = max(al, key=lambda h: h["bit"])
                les = walk(best, cds_codon0, len(cds2_seq))
                for x in les:
                    lesrows.append(dict(genome=lab, **x))
                n_fs = sum(x["effect"] == "frameshift" for x in les)
                n_st = sum(x["kind"] == "stop" for x in les)
                row.update(cds2_aln_qstart=best["qs"], cds2_aln_qend=best["qe"], cds2_aln_pid=best["pid"],
                           cds2_frameshifts=n_fs, cds2_stops=n_st,
                           cds2_inframe_indels=sum(x["effect"] == "in-frame" for x in les),
                           n_in_locus=seq.upper().count("N"))
            summ.append(row)
    pd.DataFrame(hsp_rows).sort_values(["genome", "mouse_start"]).to_csv(RES / "locus_hsps.tsv", sep="\t", index=False)
    s = pd.DataFrame(summ)
    s.to_csv(RES / "locus_summary.tsv", sep="\t", index=False)
    pd.DataFrame(lesrows, columns=["genome", "kind", "length", "codon", "effect"]).sort_values(
        ["genome", "codon", "kind"]).to_csv(RES / "remnant_lesions.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(s.to_string(index=False))


if __name__ == "__main__":
    main()
