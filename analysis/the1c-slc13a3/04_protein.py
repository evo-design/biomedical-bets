#!/usr/bin/env python3
"""Structure of the THE1C-initiated SLC13A3 transcript and its predicted protein (a prediction, not a measurement).

Exon model: a first exon running from the 5' end of the THE1C element (UCSC RepeatMasker, minus strand) to the
observed donor (the base before the junction), spliced to SLC13A3 exon 11 and the downstream exons of the MANE Select
transcript (GENCODE v44). The transcription start inside the THE1C is not known; the 5' end of the element is the
longest exon the element can supply. The predicted protein starts at the first ATG in this exon whose reading frame
continues into SLC13A3 without a stop codon.

The canonical sequence is checked against UniProt (reviewed human proteome); the membrane segments of SLC13A3 that the
predicted protein keeps and the uniqueness of every 8- to 11-residue peptide containing a new residue (exact match
against all reviewed human proteins) are reported.

Output: results/protein.tsv (one row of key values).
"""
import re
import subprocess

import pandas as pd
from pyfaidx import Fasta

from common import RES, PUBLIC, CHROM, J_START, J_END, STRAND, THE1C, SLC13A3_MANE

CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
k = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[k]
            k += 1


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))[::-1]


# --- THE1C element containing the donor (RepeatMasker, 0-based start in the file)
rm = pd.read_csv(PUBLIC / "hg38" / "rmsk.txt.gz", sep="\t", header=None, usecols=[5, 6, 7, 9, 10, 11, 12],
                 names=["chrom", "start0", "end", "strand", "name", "cls", "family"])
donor = J_END + 1   # first exonic base after the intron end = last base of the THE1C exon (minus strand)
hit = rm[(rm.chrom == CHROM) & (rm.start0 < donor) & (rm.end >= donor)]
if len(hit) != 1:
    raise RuntimeError(f"{len(hit)} RepeatMasker elements at the donor")
te = hit.iloc[0]
print("donor element:", te.to_dict(), flush=True)
assert (te["name"], CHROM, int(te.start0) + 1, int(te.end), te.strand) == ("THE1C",) + THE1C, te

# --- MANE Select exons and CDS of SLC13A3
ex, cds = [], []   # CDS includes the stop codon (GENCODE lists it as a separate stop_codon feature)
gtf = subprocess.run(f"zcat {PUBLIC / 'raw' / 'gencode_v44_annotation.gtf.gz'} | grep -F {SLC13A3_MANE}",
                     shell=True, check=True, capture_output=True, text=True).stdout
for ln in gtf.splitlines():
    p = ln.split("\t")
    if p[2] in ("exon", "CDS", "stop_codon"):
        n = int(re.search(r'exon_number (\d+)', p[8]).group(1))
        (ex if p[2] == "exon" else cds).append((n, int(p[3]), int(p[4])))
ex = sorted(ex)
cds = sorted(cds, key=lambda c: (c[0], -c[2]))   # 5'->3' on the minus strand
ex11 = [e for e in ex if e[2] == J_START - 1]
if len(ex11) != 1:
    raise RuntimeError("acceptor is not the 5' end of an annotated MANE exon")
acc_exon = ex11[0][0]
print("acceptor exon number:", acc_exon, flush=True)

g = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)


def seg(s, e):   # 1-based inclusive, minus-strand sequence 5'->3'
    return revcomp(g[CHROM][s - 1:e])


# canonical protein
canon_nt = "".join(seg(s, e) for _, s, e in cds)
canon = translate(canon_nt)
assert canon.startswith("M") and canon.endswith("*"), canon[:10]
canon = canon[:-1]
# codon offset of exon 11 in the canonical CDS
nt_before = sum(e - s + 1 for n, s, e in cds if n < acc_exon)
cds11 = [c for c in cds if c[0] == acc_exon][0]
assert cds11[2] == J_START - 1

# THE1C exon (5' end of element -> donor), then exon 11 .. last exon (CDS part through the stop codon)
the1c_exon = seg(donor, THE1C[2])
downstream = "".join(seg(s, e) for n, s, e in cds if n >= acc_exon)
mrna = the1c_exon + downstream
L = len(the1c_exon)
frame_needed = (L - (nt_before % 3)) % 3   # ATG position (0-based in the exon) must have this value mod 3
orf = None
for m in re.finditer("(?=ATG)", the1c_exon):
    i = m.start()
    if i % 3 != frame_needed:
        continue
    prot = translate(mrna[i:])
    stop = prot.find("*")
    if stop * 3 + i >= L:   # no stop before the junction: reads into SLC13A3
        orf = (i, prot[:stop])
        break
if orf is None:
    raise RuntimeError("no in-frame ATG in the THE1C exon")
i, prot = orf
n_exon_codons = (L - i) // 3          # whole codons inside the THE1C exon
split = (L - i) % 3 != 0
# residues not encoded by canonical SLC13A3: compare the C-terminal part with the canonical protein
first_canon = nt_before // 3            # index (0-based) of the first canonical residue wholly or partly in exon 11
tail = canon[first_canon + (1 if nt_before % 3 else 0):]
assert prot.endswith(tail), "predicted protein does not end in the canonical SLC13A3 sequence"
# extend the shared C-terminal part through any residues that match by chance at the junction
shared = len(tail)
while shared < len(prot) and shared < len(canon) and prot[-shared - 1] == canon[-shared - 1]:
    shared += 1
novel = len(prot) - shared
lost = len(canon) - shared
print("residues encoded by exon 11 onward:", len(tail), "; shared C-terminal residues:", shared, flush=True)
# ATGs upstream of the predicted one (used if transcription starts near the element's 5' end): their reading frames
up_atgs = []
for m in re.finditer("(?=ATG)", the1c_exon[:i]):
    j = m.start()
    pj = translate(mrna[j:])
    up_atgs.append((j, pj.find("*"), j % 3 == frame_needed))   # offset, codons before the first stop, SLC13A3 frame
print("upstream ATGs (offset, codons to stop, in SLC13A3 frame):", up_atgs, flush=True)
row = dict(te_name=te["name"], te_family=te.family, te_class=te.cls, te_start=int(te.start0) + 1, te_end=int(te.end),
           te_strand=te.strand, donor=donor, donor_in_te=True, exon_len_from_te_5p=L,
           acceptor_exon_number=acc_exon, mane=SLC13A3_MANE, canonical_length=len(canon),
           atg_offset_in_exon=i, atg_genomic=THE1C[2] - i, codon_split_at_junction=split,
           predicted_length=len(prot), novel_residues=novel, lost_residues=lost, encoded_from_exon11=len(tail), shared_c_terminal=shared,
           novel_sequence=prot[:novel], junction_context=prot[:novel] + "|" + prot[novel:novel + 13],
           atgs_in_exon=len(re.findall("(?=ATG)", the1c_exon)), upstream_atgs=len(up_atgs),
           upstream_atg_offsets=";".join(str(a) for a, _, _ in up_atgs),
           upstream_orf_codons=";".join(str(b) for _, b, _ in up_atgs),
           upstream_orfs_stop_before_atg=all(a + 3 * (b + 1) <= i for a, b, _ in up_atgs),
           upstream_orf_max_codons=max((b for _, b, _ in up_atgs), default=0))
# --- UniProt (reviewed human proteome): canonical sequence check, retained membrane segments, k-mer uniqueness
up = pd.read_csv(PUBLIC / "data" / "uniprot" / "human_reviewed_proteome.tsv", sep="\t", dtype=str,
                 usecols=["Entry", "Gene Names (primary)", "Transmembrane", "Sequence"])
me = up[up["Gene Names (primary)"] == "SLC13A3"]
if len(me) != 1:
    raise RuntimeError("SLC13A3 not unique in UniProt table")
me = me.iloc[0]
first_kept = lost + 1        # 1-based canonical residue at which the shared C-terminal part starts
tms = [(int(a), int(b)) for a, b in re.findall(r"TRANSMEM (\d+)\.\.(\d+)", me.Transmembrane)]
kept = [t for t in tms if t[1] >= first_kept]
row.update(uniprot=me.Entry, uniprot_matches_gencode=(me.Sequence == canon), tm_segments=len(tms),
           tm_segments_kept_any=len(kept), tm_segments_kept_whole=sum(t[0] >= first_kept for t in kept),
           first_kept_residue=first_kept)
others = "|".join(up.Sequence.dropna())
kmers = sorted({prot[i:i + k] for k in range(8, 12) for i in range(0, novel) if i + k <= len(prot)})
row.update(kmers_8_11=len(kmers), kmers_in_proteome=sum(km in others for km in kmers))
pd.DataFrame([row]).to_csv(RES / "protein.tsv", sep="\t", index=False)
for k_, v in row.items():
    print(f"{k_}\t{v}", flush=True)
print("done", flush=True)
