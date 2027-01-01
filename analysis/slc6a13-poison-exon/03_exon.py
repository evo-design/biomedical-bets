"""Step 3. What inclusion of the cassette exon chr12:238,171-238,343 (as annotated in the decay transcript
ENST00000542272) does to the MANE Select SLC6A13 transcript. Reads the splice-site dinucleotides flanking the exon,
inserts the exon between MANE exons 242,614-242,754 and 237,926-238,010 (minus strand), translates, and locates the
first stop relative to the last exon-exon junction (the 55-nt rule for nonsense-mediated decay). Also lists the Ensembl
transcripts that contain or overlap the exon. Writes results/exon_frame.tsv and results/numbers_03.json."""
import csv
import json

from common import DL, EXON, MANE, QTL_BIN, QTL_BIN_REST, RES, write_json

OFF = 220000   # the sequence file holds chr12:220,000-265,000 (GRCh38, forward strand)
seq = open(DL / "ensembl" / "chr12_220000_265000_fwd.txt").read().strip().upper()
feats = [l.split("\t") for l in open(DL / "ensembl" / "mane_SLC6A13_features.tsv").read().strip().split("\n")]
comp = str.maketrans("ACGT", "TGCA")


def minus(s, e):
    return seq[s - OFF:e - OFF + 1].translate(comp)[::-1]


bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
code = {a + b + c: aas[16 * i + 4 * j + k] for i, a in enumerate(bases) for j, b in enumerate(bases) for k, c in enumerate(bases)}


def tr(s):
    return "".join(code.get(s[k:k + 3], "X") for k in range(0, len(s) - 2, 3))


cds = sorted([(int(f[1]), int(f[2])) for f in feats if f[0] == "CDS"], key=lambda x: -x[0])
exons = sorted([(int(f[1]), int(f[2])) for f in feats if f[0] == "exon"], key=lambda x: -x[0])
start_g = max(int(f[2]) for f in feats if f[0] == "start_codon")
ref = "".join(minus(s, e) for s, e in cds)
p = tr(ref)
assert p.startswith("M") and "*" not in p   # CDS features exclude the stop codon
UP = (242614, 242754)   # MANE exon upstream (5') of the cassette
DOWN = (237926, 238010)  # MANE exon downstream (3') of the cassette
alt = "".join(minus(s, e) + (minus(*EXON) if (s, e) == UP else "") for s, e in cds)
pa = tr(alt)
stop_aa = pa.find("*")
# transcript coordinates of exon junctions in the exon-included mRNA, shifted to CDS coordinates
exl = []
for s, e in exons:
    exl.append((s, e))
    if (s, e) == UP:
        exl.append(EXON)
cum, junc, cds_off = 0, [], None
for s, e in exl:
    if s <= start_g <= e:
        cds_off = cum + (e - start_g)
    cum += e - s + 1
    junc.append(cum)
last_junc_cds = junc[-2] - cds_off
stop_nt = stop_aa * 3
n_up = sum(e - s + 1 for s, e in cds if s >= UP[0])
# transcripts containing the exon (Ensembl lookup, GRCh38)
lk = json.load(open(DL / "ensembl" / "ens_SLC6A13_lookup.json"))
ens_release = json.load(open(DL / "ensembl" / "ensembl_release.json"))["releases"]
assert len(ens_release) == 1, ens_release
carriers, overlaps = [], []
for t in lk["Transcript"]:
    for x in t["Exon"]:
        if x["start"] <= EXON[0] and x["end"] >= EXON[1]:
            carriers.append((t["id"], t["biotype"], x["start"], x["end"]))
        if x["start"] <= EXON[1] and x["end"] >= EXON[0]:
            overlaps.append((t["id"], t["biotype"], x["start"], x["end"]))
carriers.sort()
overlaps.sort()
# splice sites on the minus strand: acceptor = the two intron bases 5' of the exon (just above EXON[1]), donor = the two
# intron bases 3' of it (just below EXON[0])
acceptor, donor = minus(EXON[1] + 1, EXON[1] + 2), minus(EXON[0] - 2, EXON[0] - 1)
mane_internal = exons[1:-1]
mane_ss_ok = all(minus(e + 1, e + 2) == "AG" for s, e in mane_internal) and all(minus(s - 2, s - 1) == "GT" for s, e in mane_internal)
assert mane_ss_ok, "MANE internal exons do not all have AG/GT splice sites: strand or offset error"
mane_exon_numbers = {(s, e): i + 1 for i, (s, e) in enumerate(exons)}
num = dict(exon_start=EXON[0], exon_end=EXON[1], exon_len=EXON[1] - EXON[0] + 1, exon_len_mod3=(EXON[1] - EXON[0] + 1) % 3,
           mane_cds_nt=len(ref), mane_protein_aa=len(p), frameshift_after_aa=n_up // 3, first_stop_aa=stop_aa,
           stop_nt_upstream_of_last_junction=last_junc_cds - (stop_nt + 3),
           stop_within_exon=bool(n_up <= stop_nt < n_up + EXON[1] - EXON[0] + 1), exon_codons_before_stop=stop_aa - n_up // 3,
           nmd_competent=bool(last_junc_cds - (stop_nt + 3) > 55),
           mane_exon_up=mane_exon_numbers[UP], mane_exon_down=mane_exon_numbers[DOWN], n_mane_exons=len(exons),
           carriers=[list(c) for c in carriers], n_carriers=len(carriers),
           overlapping=[list(c) for c in overlaps], n_overlapping=len(overlaps),
           exon_acceptor=acceptor, exon_donor=donor, mane_internal_splice_sites_canonical=mane_ss_ok,
           qtl_bin_start=QTL_BIN[0], qtl_bin_end=QTL_BIN[1], qtl_bin_len=QTL_BIN[1] - QTL_BIN[0] + 1,
           qtl_bin_acceptor_side=minus(QTL_BIN[1] + 1, QTL_BIN[1] + 2), qtl_bin_rest_len=QTL_BIN_REST[1] - QTL_BIN_REST[0] + 1,
           mane_carries_exon=any(c[0] == MANE for c in carriers),
           carrier_biotypes=sorted({c[1] for c in carriers}),
           mane_exon_up_start=UP[0], mane_exon_up_end=UP[1], mane_exon_down_start=DOWN[0], mane_exon_down_end=DOWN[1],
           rs10774021_pos_grch38=240132, ensembl_release=ens_release[0])
with open(RES / "exon_frame.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["transcript", "biotype", "exon_start", "exon_end", "contains_whole_exon"])
    for c in overlaps:
        w.writerow(list(c) + [c in carriers])
write_json(num, RES / "numbers_03.json")
print(num)
