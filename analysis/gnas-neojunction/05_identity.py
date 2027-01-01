#!/usr/bin/env python3
"""Which GNAS junctions encode the published neoantigen SLLLPSFHL, and since when reference annotations contain it.

1. Find the 27 nt that encode the peptide in hg38 (both strands, all frames, GNAS locus).
2. For every GENCODE v48 protein-coding GNAS transcript reaching the last exon, shift each acceptor and donor
   downstream of the start codon by -12..+12 nt (AG acceptor or GT donor required) and translate from the annotated
   start codon; record the junctions whose protein contains the peptide.
3. Check whether the shifted intron (chr20:58,910,402-58,910,684) is part of any transcript in GENCODE releases 33 (the
   release the paper used to define non-annotated junctions), 44 and 48.
4. Read the UniProt record A0A590UJS2 (current entry and fixed UniSave versions) for the peptide, the Ensembl
   cross-reference and membership of the human reference proteome UP000005640.
Outputs (results/): peptide_junctions.tsv, annotation_history.tsv, uniprot_versions.tsv, nj_protein.tsv."""
import gzip
import json
import re

import polars as pl
from Bio.Seq import Seq
from pyfaidx import Fasta

from gnas import JX, OWN, PEPTIDE, PUBLIC, write_tsv

LO, HI = 58839000, 58912500
fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)


def seq(a, b):
    return fa["chr20"][a - 1:b]


region = seq(LO, HI)
hits = []
rc = str(Seq(region).reverse_complement())
for strand, s in (("+", region), ("-", rc)):
    for fr in range(3):
        aa = str(Seq(s[fr:fr + (len(s) - fr) // 3 * 3]).translate())
        for m in re.finditer(PEPTIDE, aa):
            i = fr + 3 * m.start()
            if strand == "+":
                hits.append((strand, LO + i, LO + i + 26))
            else:
                hits.append((strand, LO + len(s) - 1 - (i + 26), LO + len(s) - 1 - i))
if len(hits) != 1:
    raise SystemExit(f"expected one genomic match for {PEPTIDE}, found {hits}")
pep_strand, pep_lo, pep_hi = hits[0]
print("peptide-encoding 27 nt:", hits, flush=True)


def gtf_gnas(path):
    tx = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("chr20\t") or 'gene_name "GNAS";' not in line:
                continue
            r = line.rstrip("\n").split("\t")
            if r[2] not in ("exon", "CDS"):
                continue
            tid = re.search(r'transcript_id "([^"]+)"', r[8]).group(1)
            t = tx.setdefault(tid, dict(type=re.search(r'transcript_type "([^"]+)"', r[8]).group(1),
                                        name=re.search(r'transcript_name "([^"]+)"', r[8]).group(1),
                                        tsl=(re.search(r'transcript_support_level "([^"]+)"', r[8]) or [None, "NA"])[1],
                                        mane='tag "MANE_Select"' in r[8], exon=[], CDS=[]))
            t[r[2]].append((int(r[3]), int(r[4])))
    if not tx:
        raise SystemExit(f"no GNAS transcripts in {path}")
    return tx


def introns(ex):
    ex = sorted(ex)
    return [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]


def translate_from(exons, cds_start):
    s, started = "", False
    for a, b in exons:
        if not started:
            if a <= cds_start <= b:
                s += seq(cds_start, b)
                started = True
        else:
            s += seq(a, b)
    return str(Seq(s[:len(s) // 3 * 3]).translate()).split("*")[0]


GT = {33: OWN / "gencode" / "gencode.v33.annotation.gtf.gz",
      44: PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz",
      48: OWN / "gencode" / "gencode.v48.annotation.gtf.gz"}
tx48 = gtf_gnas(GT[48])

# ---------------- peptide scan over shifted junctions ----------------
res = []
n_tx = 0
for tid, t in sorted(tx48.items()):
    if t["type"] != "protein_coding" or not t["CDS"]:
        continue
    ex = sorted(t["exon"])
    if all(x[1] < 58900000 for x in ex):
        continue
    n_tx += 1
    cs = sorted(t["CDS"])[0][0]
    ref = translate_from(ex, cs)
    for k in range(1, len(ex)):
        if ex[k][0] < cs:
            continue
        a0, dn = ex[k][0], ex[k - 1][1]
        for d in range(-12, 13):
            if d == 0:
                continue
            na = a0 + d
            if seq(na - 2, na - 1) == "AG" and na <= ex[k][1]:
                p = translate_from(ex[:k] + [(na, ex[k][1])] + ex[k + 1:], cs)
                res.append((tid, "acceptor", d, dn + 1, na - 1, PEPTIDE in p, PEPTIDE in ref))
            nd = dn + d
            if seq(nd + 1, nd + 2) == "GT" and nd >= ex[k - 1][0] and nd >= cs:
                p = translate_from(ex[:k - 1] + [(ex[k - 1][0], nd)] + ex[k:], cs)
                res.append((tid, "donor", d, nd + 1, a0 - 1, PEPTIDE in p, PEPTIDE in ref))
R = pl.DataFrame(res, schema=["transcript", "event", "shift", "intron_start", "intron_end", "contains_peptide",
                              "reference_contains_peptide"], orient="row").unique().sort("intron_start", "intron_end", "transcript")
# junctions that encode the peptide in transcripts whose reference protein does not already contain it (i.e. the
# peptide is created by the shift), grouped by junction
pj = (R.filter(pl.col("contains_peptide") & ~pl.col("reference_contains_peptide"))
       .group_by(["event", "shift", "intron_start", "intron_end"])
       .agg(pl.col("transcript").n_unique().alias("n_transcripts"))
       .with_columns(pl.lit(n_tx).alias("n_transcripts_scanned"),
                     pl.lit(int(R.height)).alias("n_variants_scanned"),
                     pl.lit(f"chr20:{pep_lo}-{pep_hi}({pep_strand})").alias("peptide_locus"))
       .sort("intron_start", "intron_end"))
write_tsv(pj, "peptide_junctions.tsv")
print(pj, flush=True)
local = pj.filter(pl.col("intron_start").is_between(58910390, 58910420) & pl.col("intron_end").is_between(58910670, 58910700))
want = {JX["nj"], JX["nj8"], JX["don4"]}
got = {(r["intron_start"], r["intron_end"]) for r in local.iter_rows(named=True)}
if got != want:
    raise SystemExit(f"local peptide-encoding junctions {got} differ from {want}")

# ---------------- annotation history of the shifted intron ----------------
ah = []
for rel, path in GT.items():
    tx = tx48 if rel == 48 else gtf_gnas(path)
    with_nj = sorted(tid for tid, t in tx.items() if JX["nj"] in introns(t["exon"]))
    with_can = sum(JX["can"] in introns(t["exon"]) for t in tx.values())
    ah.append(dict(gencode_release=rel, n_gnas_transcripts=len(tx), n_with_canonical_intron=with_can,
                   n_with_shifted_intron=len(with_nj), transcripts_with_shifted_intron=";".join(with_nj),
                   names=";".join(tx[t]["name"] for t in with_nj), types=";".join(tx[t]["type"] for t in with_nj),
                   tsl=";".join(tx[t]["tsl"] for t in with_nj)))
write_tsv(pl.DataFrame(ah), "annotation_history.tsv")
print(pl.DataFrame(ah), flush=True)

# ---------------- UniProt A0A590UJS2 ----------------
U = OWN / "uniprot"
entry = json.load(open(U / "A0A590UJS2.json"))
xref = entry.get("uniProtKBCrossReferences", [])
prot = [x["id"] for x in xref if x["database"] == "Proteomes"]
ens = [x["id"] for x in xref if x["database"] == "Ensembl"]
hist = {r["entryVersion"]: r for r in json.load(open(U / "unisave.json"))["results"]}
uv = []
for v in (1, 9, 10, 34):
    txt = open(U / f"A0A590UJS2_v{v}.fasta").read().split("\n")
    s = "".join(x for x in txt if not x.startswith(">"))
    if not s:
        raise SystemExit(f"empty UniSave sequence for version {v}")
    h = hist[v]
    uv.append(dict(entry_version=v, sequence_version=h["sequenceVersion"], first_release=h["firstRelease"],
                   first_release_date=h["firstReleaseDate"], length=len(s), contains_peptide=PEPTIDE in s,
                   c_terminus=s[-16:]))
UV = pl.DataFrame(uv).with_columns(
    pl.lit(entry["entryType"]).alias("entry_type"), pl.lit(";".join(prot)).alias("proteomes"),
    pl.lit(";".join(ens)).alias("ensembl_transcript"),
    pl.lit(entry["entryAudit"]["lastSequenceUpdateDate"]).alias("last_sequence_update"),
    pl.lit(entry["entryAudit"]["entryVersion"]).alias("current_entry_version"),
    pl.lit(entry["sequence"]["value"].find(PEPTIDE) + 1).alias("peptide_start_current"))
write_tsv(UV, "uniprot_versions.tsv")
print(UV, flush=True)

# ---------------- protein made by the NJ in the main isoform ----------------
mane = [tid for tid, t in tx48.items() if t["type"] == "protein_coding" and t["CDS"] and JX["can"] in introns(t["exon"])]
rows = []
for tid in sorted(mane):
    t = tx48[tid]
    ex = sorted(t["exon"])
    cs = sorted(t["CDS"])[0][0]
    ref = translate_from(ex, cs)
    k = [i for i in range(1, len(ex)) if ex[i][0] == JX["can"][1] + 1][0]
    alt = translate_from(ex[:k] + [(JX["nj"][1] + 1, ex[k][1])] + ex[k + 1:], cs)
    common = next((i for i in range(min(len(ref), len(alt))) if ref[i] != alt[i]), min(len(ref), len(alt)))
    rows.append(dict(transcript=tid, name=t["name"], mane_select=t["mane"], ref_len=len(ref), nj_len=len(alt), shared_prefix=common,
                     frameshift_tail=alt[common:], nj_contains_peptide=PEPTIDE in alt))
NP = pl.DataFrame(rows).sort("transcript")
write_tsv(NP, "nj_protein.tsv")
print(NP.select("transcript", "name", "ref_len", "nj_len", "shared_prefix", "frameshift_tail"), flush=True)
