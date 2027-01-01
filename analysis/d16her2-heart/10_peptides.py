#!/usr/bin/env python3
"""Can public proteomics see d16HER2 protein? In-silico digestion around the exon 15-17 junction, and a look-up of the
candidate peptides in GPMDB (a public repository of re-analysed mass-spectrometry data; https://gpmdb.thegpm.org).

1. Translate MANE ERBB2 (GENCODE v44 CDS, hg38) and check it against UniProt P04626; remove the 16 residues encoded by
   exon 16 to obtain d16HER2 (UniProt lists the same deletion, residues 633-648, in isoform P04626-6).
2. Digest both proteins with trypsin, Lys-C, Glu-C, Asp-N and chymotrypsin (up to one missed cleavage) and list the
   peptides that span the junction (d16HER2) or cover exon 16 (full-length HER2), with their length and overlap with
   the transmembrane helix (UniProt TRANSMEM).
3. Look up every listed peptide of 6-50 residues in GPMDB (observation counts; cached).
Outputs: results/junction_peptides.tsv, results/n10.json
"""
import json
from common import *
from pyfaidx import Fasta

CODON = {}
bases = "TCAG"
aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(bases):
    for j, b in enumerate(bases):
        for k, c in enumerate(bases):
            CODON[a + b + c] = aa[16 * i + 4 * j + k]

cds = []
with gzip.open(GTF, "rt") as f:
    for ln in f:
        if 'gene_name "ERBB2";' in ln and "MANE_Select" in ln:
            p = ln.split("\t")
            if p[2] == "CDS":
                cds.append((int(p[3]), int(p[4])))
cds.sort()
fa = Fasta(str(HG38), as_raw=True, sequence_always_upper=True)
seq = "".join(fa["chr17"][a - 1:b] for a, b in cds)
prot = "".join(CODON[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3)).rstrip("*")
uni = "".join(open(BIG / "uniprot" / "P04626_isoforms.fasta").read().split(">")[1].split("\n")[1:])
assert prot == uni, "MANE translation differs from UniProt P04626"
ex, J = erbb2_junctions()
e16 = (int(ex.loc[16, "start"]), int(ex.loc[16, "end"]))
before = sum(b - a + 1 for a, b in cds if b < e16[0])          # CDS nucleotides upstream of exon 16
seq16 = seq[:before] + seq[before + 48:]
d16 = "".join(CODON[seq16[i:i + 3]] for i in range(0, len(seq16) - 2, 3)).rstrip("*")
assert len(d16) == len(prot) - 16
# 0-based index r0 such that d16 = prot[:r0] + prot[r0 + 16:]; exon 16 starts mid-codon, so take the placement that
# UniProt uses (residues 633-648 missing in isoform P04626-6) after checking that it is consistent
cands = [r for r in range(len(prot) - 16) if prot[:r] + prot[r + 16:] == d16]
assert 632 in cands, cands
r0 = 632
txt = open(BIG / "uniprot" / "P04626.txt").read()
tm = re.search(r"FT   TRANSMEM\s+(\d+)\.\.(\d+)", txt)
tm = (int(tm.group(1)), int(tm.group(2)))   # 1-based, full-length numbering
iso6 = [s for s in open(BIG / "uniprot" / "P04626_isoforms.fasta").read().split(">") if s.startswith("sp|P04626-6|")]
iso6 = "".join(iso6[0].split("\n")[1:])
junction_ok = d16[r0 - 10:r0 + 10] in iso6


def sites(p, enzyme):
    """0-based positions after which the enzyme cuts."""
    cut = []
    for i in range(len(p) - 1):
        a, b = p[i], p[i + 1]
        if enzyme == "trypsin" and a in "KR" and b != "P":
            cut.append(i)
        elif enzyme == "Lys-C" and a == "K":
            cut.append(i)
        elif enzyme == "Glu-C" and a == "E":
            cut.append(i)
        elif enzyme == "Asp-N" and b == "D":
            cut.append(i)
        elif enzyme == "chymotrypsin" and a in "FYWL" and b != "P":
            cut.append(i)
    return cut


def peptides(p, enzyme, mc=1):
    c = [-1] + sites(p, enzyme) + [len(p) - 1]
    out = []
    for i in range(len(c) - 1):
        for m in range(mc + 1):
            if i + m + 1 < len(c):
                s, e = c[i] + 1, c[i + m + 1]       # inclusive 0-based
                out.append((s, e, m))
    return out


rows = []
for enz in ["trypsin", "Lys-C", "Glu-C", "Asp-N", "chymotrypsin"]:
    for s, e, m in peptides(d16, enz):
        if s <= r0 - 1 and e >= r0:                       # spans the junction (residues r0-1 | r0 in d16 numbering)
            fl_s, fl_e = s + 1, e + 1 + 16                # 1-based full-length numbering of the span ends
            rows.append({"protein": "d16HER2", "enzyme": enz, "missed": m, "peptide": d16[s:e + 1], "length": e - s + 1,
                         "start_fl": s + 1, "end_fl": fl_e,
                         "overlaps_tm": bool(fl_e >= tm[0] and s + 1 <= tm[1])})
    for s, e, m in peptides(prot, enz):
        if s <= r0 + 15 and e >= r0:                      # covers part of exon 16 in full-length HER2
            rows.append({"protein": "HER2", "enzyme": enz, "missed": m, "peptide": prot[s:e + 1], "length": e - s + 1,
                         "start_fl": s + 1, "end_fl": e + 1, "overlaps_tm": bool(e + 1 >= tm[0] and s + 1 <= tm[1])})
P = pd.DataFrame(rows).drop_duplicates(["protein", "enzyme", "peptide"])
P["observable_length"] = P.length.between(7, 35)

cache = BIG / "gpmdb" / "peptide_counts.json"
cache.parent.mkdir(parents=True, exist_ok=True)
got = json.load(open(cache)) if cache.exists() else {}
for pep in sorted(set(P.peptide)):
    if pep in got or not 6 <= len(pep) <= 50:
        continue
    r = fetch(f"https://rest.thegpm.org/1/peptide/count/seq={pep}", timeout=120)
    got[pep] = int(json.loads(r)[0])
    time.sleep(0.5)
json.dump(dict(sorted(got.items())), open(cache, "w"), indent=1)
P["gpmdb_observations"] = P.peptide.map(got)
P = P.sort_values(["protein", "enzyme", "missed", "start_fl"])
P.to_csv(RES / "junction_peptides.tsv", sep="\t", index=False)

N = {"translation_matches_uniprot": True, "exon16_residues_fl": [r0 + 1, r0 + 16], "exon16_peptide": prot[r0:r0 + 16],
     "tm_helix": list(tm), "junction_in_uniprot_isoform6": bool(junction_ok),
     "junction_context": d16[r0 - 8:r0] + "|" + d16[r0:r0 + 8]}
for enz, d in P[(P.protein == "d16HER2") & (P.missed == 0)].groupby("enzyme"):
    r = d.iloc[0]
    N.setdefault("junction_peptide_0mc", {})[enz] = {"peptide": r.peptide, "length": int(r.length),
                                                     "overlaps_tm": bool(r.overlaps_tm),
                                                     "gpmdb": None if pd.isna(r.gpmdb_observations) else int(r.gpmdb_observations)}
# counts are of distinct peptides: trypsin and Lys-C can give the same peptide, which is counted once
U = P.drop_duplicates(["protein", "peptide"])
N["d16_peptides_observed_in_gpmdb"] = int((U[U.protein == "d16HER2"].gpmdb_observations.fillna(0) > 0).sum())
N["d16_peptides_queried"] = int(U[U.protein == "d16HER2"].gpmdb_observations.notna().sum())
N["fl_exon16_peptides_observed_in_gpmdb"] = int((U[U.protein == "HER2"].gpmdb_observations.fillna(0) > 0).sum())
N["fl_exon16_peptides_queried"] = int(U[U.protein == "HER2"].gpmdb_observations.notna().sum())
N["fl_exon16_max_gpmdb"] = int(P[P.protein == "HER2"].gpmdb_observations.fillna(0).max())
json.dump(N, open(RES / "n10.json", "w"), indent=1, sort_keys=True, default=str)
print(P[["protein", "enzyme", "missed", "peptide", "length", "overlaps_tm", "gpmdb_observations"]].to_string())
print(json.dumps(N, indent=1, default=str))
