#!/usr/bin/env python3
"""Structure of the event: MANE exons around the cassette (GENCODE v44), whether any GENCODE v44 or CHESS 3.1.3
transcript contains the cassette, splice-site motifs (hg38), translation of the cassette in the MANE frame, the UniProt
topology of the affected residues, and the junction uid in SNAF's analysis script.
Writes results/structure.json."""
import gzip
import json
import re

from pyfaidx import Fasta

from sema import (ANNOT, CASSETTE, CHROM, GTF, HG38, J, MANE_TX, OWN, RES, SNAF_UID, UNIPROT, dump)

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
      "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s):
    return "".join(CODON.get(s[i:i + 3].upper(), "X") for i in range(0, len(s) - 2, 3))


def attrs(field):
    return dict(re.findall(r'(\S+) "?([^";]*)"?;', field))


def gtf_rows(path, chrom, lo, hi):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            if x[0] != chrom or int(x[4]) < lo or int(x[3]) > hi:
                continue
            yield x[2], int(x[3]), int(x[4]), x[6], x[8]


lo, hi = 116443000, 116575000
# ---- GENCODE v44: MANE exons and CDS of SEMA6A; any transcript with the cassette ----
exons, cds, gencode_cassette, gencode_introns = {}, [], [], set()
tx_exons = {}
for feat, s, e, strand, a in gtf_rows(GTF, CHROM, lo, hi):
    d = attrs(a)
    if d.get("gene_name") != "SEMA6A" and feat != "exon":
        continue
    if feat == "exon":
        tx_exons.setdefault(d["transcript_id"], []).append((s, e, strand))
        if (s, e) == CASSETTE or s == CASSETTE[0] or e == CASSETTE[1]:
            gencode_cassette.append(d["transcript_id"])
    if d.get("transcript_id", "").split(".")[0] == MANE_TX:
        if 'tag "MANE_Select"' not in a:
            raise SystemExit("MANE transcript is not tagged MANE_Select in GENCODE v44")
        if feat == "exon":
            exons[int(d["exon_number"])] = (s, e)
        elif feat == "CDS":
            cds.append((s, e))
for t, ex in tx_exons.items():
    ex = sorted(ex)
    for (s1, e1, _), (s2, e2, _) in zip(ex, ex[1:]):
        gencode_introns.add((e1 + 1, s2 - 1))
up = [k for k, (s, e) in exons.items() if s == J["J1"][1] + 1]
dn = [k for k, (s, e) in exons.items() if e == J["J2"][0] - 1]
if len(up) != 1 or len(dn) != 1 or dn[0] != up[0] + 1:
    raise SystemExit(f"junction ends do not match adjacent MANE exons: {up} {dn}")
ex_up, ex_dn = up[0], dn[0]
if (J["S"][0], J["S"][1]) not in gencode_introns:
    raise SystemExit("skip junction S is not a GENCODE v44 intron")

# ---- CHESS 2.2 and 3.1.3 ----
chess = {}
for rel, fn in [("2.2", "chess2.2.gtf.gz"), ("3.1.3", "chess3.1.3.GRCh38.gtf.gz")]:
    tx, genes, src = set(), set(), set()
    for feat, s, e, strand, a in gtf_rows(ANNOT / fn, CHROM, lo, hi):
        if feat == "exon" and (s, e) == CASSETTE and strand == "-":
            d = attrs(a)
            tx.add(d["transcript_id"])
            genes.add(d.get("gene_name", d.get("gene_id", "")))
    chess[rel] = dict(transcripts=sorted(tx), genes=sorted(genes), n=len(tx))
chess_tx = chess["2.2"]["transcripts"]

# ---- hg38: motifs, cassette sequence, translation in the MANE frame ----
fa = Fasta(str(HG38), as_raw=True, sequence_always_upper=True)
chrom = fa[CHROM]


def seq(s, e):
    return chrom[s - 1:e]


motifs = {}
for k, (s, e) in J.items():
    intron = rc(seq(s, e))                     # transcript orientation (minus strand)
    motifs[k] = intron[:2] + "-" + intron[-2:]
cassette_tx = rc(seq(*CASSETTE))
cds = sorted(cds, reverse=True)                # minus strand: 5' to 3' is descending coordinates
cds_seq = "".join(rc(seq(s, e)) for s, e in cds)
ref_prot = translate(cds_seq)
# CDS offset of the last base of exon ex_up (lowest coordinate of that exon) in the spliced CDS
pos, cut = 0, None
for s, e in cds:
    if s <= exons[ex_up][0] <= e:
        cut = pos + (e - exons[ex_up][0] + 1)
        break
    pos += e - s + 1
if cut is None:
    raise SystemExit("exon with the J1 donor is not coding")
alt_seq = cds_seq[:cut] + cassette_tx + cds_seq[cut:]
alt_prot = translate(alt_seq)
if ref_prot.endswith("*"):
    ref_prot = ref_prot[:-1]
alt_stop = alt_prot.find("*")
alt_prot = alt_prot[:alt_stop] if alt_stop >= 0 else alt_prot
i = 0
while i < min(len(ref_prot), len(alt_prot)) and ref_prot[i] == alt_prot[i]:
    i += 1
k = 0
while k < min(len(ref_prot), len(alt_prot)) - i and ref_prot[-1 - k] == alt_prot[-1 - k]:
    k += 1
ref_seg = ref_prot[i:len(ref_prot) - k]
alt_seg = alt_prot[i:len(alt_prot) - k]

# ---- UniProt topology ----
up_json = json.load(open(ANNOT / f"uniprot_{UNIPROT}.json"))
canon = up_json["sequence"]["value"]
topo = []
for f in up_json.get("features", []):
    if f["type"] in ("Topological domain", "Transmembrane", "Signal"):
        topo.append(dict(type=f["type"], start=f["location"]["start"]["value"], end=f["location"]["end"]["value"],
                         description=f.get("description", "")))
extra = [t for t in topo if t["type"] == "Topological domain" and "Extracellular" in t["description"]]
tm = [t for t in topo if t["type"] == "Transmembrane"]

# ---- exon 17 and 18 residues (1-based) in the MANE protein ----
def exon_aa(exn):
    s, e = exons[exn]
    p, first, last = 0, None, None
    for cs, ce in cds:
        for g in range(ce, cs - 1, -1):
            if s <= g <= e:
                first = p if first is None else first
                last = p
            p += 1
    return first // 3 + 1, last // 3 + 1


# ---- SNAF script ----
snaf_lines = open(OWN / "snaf" / "analysis_new_e0cce1b.py.txt").read().splitlines()
hits = [(n + 1, l.strip()) for n, l in enumerate(snaf_lines) if SNAF_UID in l]
active = [h for h in hits if not h[1].startswith("#")]
uid_acceptor = int(SNAF_UID.split("_")[-1])

out = dict(
    mane_transcript=MANE_TX, exon_up=ex_up, exon_dn=ex_dn, exon_up_coords=exons[ex_up], exon_dn_coords=exons[ex_dn],
    exon_up_aa=exon_aa(ex_up), exon_dn_aa=exon_aa(ex_dn), n_mane_exons=len(exons),
    cassette=CASSETTE, cassette_len=CASSETTE[1] - CASSETTE[0] + 1, cassette_in_frame=(CASSETTE[1] - CASSETTE[0] + 1) % 3 == 0,
    cassette_seq_tx=cassette_tx, gencode_v44_transcripts_with_cassette=sorted(set(gencode_cassette)),
    J1_in_gencode=(J["J1"] in gencode_introns), J2_in_gencode=(J["J2"] in gencode_introns),
    chess=chess, n_chess22_tx=chess["2.2"]["n"], n_chess313_tx=chess["3.1.3"]["n"],
    motifs=motifs, ref_protein_len=len(ref_prot), ref_matches_uniprot=(ref_prot == canon), alt_protein_len=len(alt_prot),
    alt_has_premature_stop=(alt_stop >= 0 and alt_stop < len(alt_seq) // 3 - 1),
    replaced_ref_first=i + 1, replaced_ref=ref_seg, inserted=alt_seg, n_inserted=len(alt_seg),
    net_gain=len(alt_seg) - len(ref_seg),
    insert_gravy=sum(KD[a] for a in alt_seg) / len(alt_seg), protein_gravy=sum(KD[a] for a in canon) / len(canon),
    uniprot_topology=topo, extracellular=[(t["start"], t["end"]) for t in extra], transmembrane=[(t["start"], t["end"]) for t in tm],
    snaf_uid=SNAF_UID, snaf_uid_lines=hits, snaf_uid_active_lines=active, snaf_uid_acceptor=uid_acceptor,
    snaf_uid_acceptor_is_cassette_end=(uid_acceptor == CASSETTE[1]), snaf_uid_line_norm_false=all("norm=False" in h[1] for h in active),
    uniprot_entry_version=up_json.get("entryAudit", {}).get("entryVersion"),
    uniprot_last_update=up_json.get("entryAudit", {}).get("lastAnnotationUpdateDate"),
)
pos_rep = out["replaced_ref_first"]
out["replaced_in_extracellular"] = any(s <= pos_rep <= e for s, e in out["extracellular"])
RES.mkdir(parents=True, exist_ok=True)
dump(out, RES / "structure.json")
for k in ["exon_up", "exon_dn", "exon_up_aa", "exon_dn_aa", "cassette_len", "cassette_in_frame", "gencode_v44_transcripts_with_cassette",
          "J1_in_gencode", "J2_in_gencode", "chess", "motifs", "ref_matches_uniprot", "replaced_ref_first",
          "replaced_ref", "inserted", "n_inserted", "net_gain", "insert_gravy", "protein_gravy", "extracellular", "transmembrane",
          "replaced_in_extracellular", "snaf_uid_active_lines", "snaf_uid_acceptor_is_cassette_end", "snaf_uid_line_norm_false"]:
    print(k, out[k])
for cond, msg in [(out["cassette_in_frame"], "cassette not in frame"), (out["ref_matches_uniprot"], "MANE translation != UniProt"),
                  (not out["gencode_v44_transcripts_with_cassette"], "cassette in GENCODE"), (out["n_chess22_tx"] > 0, "cassette not in CHESS 2.2"),
                  (len(active) == 1, "SNAF uid not found once"), (out["snaf_uid_acceptor_is_cassette_end"], "uid acceptor mismatch")]:
    if not cond:
        raise SystemExit("CHECK FAILED: " + msg)
