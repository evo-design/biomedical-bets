#!/usr/bin/env python3
"""Is the L1PA2 that starts L1-MET present at the orthologous position in apes and in toxicology species?

UCSC net alignments of hg38 to chimpanzee (panTro6), gorilla (gorGor6), rhesus macaque (rheMac10), cynomolgus
macaque (macFas5), mouse (mm39) and rat (rn7), fetched from the UCSC REST API for chr7:116716000-116727000. The
insertion is called absent in a species when a net gap covers at least 90% of the L1PA2 interval while the matching
gap in that species' genome is shorter than 10% of it (an insertion in the human lineage or a deletion in the other);
present when no gap overlaps more than 10% of the element.
Output: results/species_l1pa2.tsv, results/numbers_species.json. Responses cached under DATA/<slug>/ucsc/."""
import json
import time
import numpy as np
import pandas as pd
from pyfaidx import Fasta
from common import BIG, RES, PUBLIC, L1PA2, fetch

OUT = BIG / "ucsc"
OUT.mkdir(parents=True, exist_ok=True)
SPECIES = [("panTro6", "chimpanzee"), ("gorGor6", "gorilla"), ("rheMac10", "rhesus macaque"),
           ("macFas5", "cynomolgus macaque"), ("mm39", "mouse"), ("rn7", "rat")]
c, a, b, _ = L1PA2
L = b - a + 1
rows, N = [], {}
for db, name in SPECIES:
    f = OUT / f"net{db}.json"
    if not f.exists():
        url = (f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=net{db[0].upper()}{db[1:]};"
               f"chrom={c};start=116716000;end=116727000")
        f.write_text(fetch(url))
        time.sleep(1)
    d = json.loads(f.read_text())
    recs = d[[k for k in d if k.startswith("net")][0]]
    best_cov, best_q = 0.0, None
    for r in recs:
        if r["type"] != "gap":
            continue
        ov = max(0, min(b, r["tEnd"]) - max(a - 1, r["tStart"]))
        if ov / L > best_cov:
            best_cov, best_q = ov / L, r["qEnd"] - r["qStart"]
    status = ("absent" if best_cov >= 0.9 and best_q is not None and best_q < 0.1 * L else
              "present" if best_cov <= 0.1 else "unclear")
    rows.append({"assembly": db, "species": name, "gap_cover_of_L1PA2": round(best_cov, 3),
                 "other_genome_gap_bp": best_q, "status": status})
    N[db] = status
pd.DataFrame(rows).to_csv(RES / "species_l1pa2.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))

# ---------------------------------------------------------------------------------------------------------------
# The gapmer target exon (L1-MET exon 2 = SEQ ID NO:1) and the patent's gapmer sites in each species.
# The orthologous position is placed from the nearest net gap upstream or downstream of the exon (+ strand),
# the species sequence around it is fetched from the UCSC REST API, and the 76-nt human exon is matched by Hamming
# distance over every offset. Reported: mismatches, the splice dinucleotides flanking the exon (AG before, GT after
# in human), and whether each gapmer's complementary site (SEQ ID NO:4 to 14, transcribed from patent column 3)
# occurs exactly in the species exon. An exon inside a net gap is reported as absent.
EX = (116724772, 116724847)                       # 1-based, + strand (MET orientation)
fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), sequence_always_upper=True)
HUM = str(fa["chr7"][EX[0] - 3:EX[1] + 2])       # 2 nt acceptor side + exon + 2 nt donor side
HEX = HUM[2:-2]
ASO = {4: "GUCUUCACCUCCAAUC", 5: "GCAGGGCUAGGACUAA", 6: "GCCUAGGCUCUCUGGC", 7: "CUAGCACAUUUUCUGC",
       8: "CUCCAAUCUAGCACAU", 9: "ACCUCCAAUCUAGCAC", 10: "CUAGGCUCUCUGGCUC", 11: "CUAAGCCUAAGGCUCUC",
       12: "GUGCAGGGCUAGGACU", 13: "AGUGCAGGGCUAGGAC", 14: "CUUCAGUGCAGGGCUA"}
RC = str.maketrans("ACGTU", "TGCAA")


def site(rna):
    """Sense-strand DNA sequence that an antisense oligonucleotide (given 5'->3' as RNA) pairs with."""
    return rna.replace("U", "T").translate(RC)[::-1]


trow = [{"assembly": "hg38", "species": "human", "status": "present", "exon_mismatches": 0,
         "acceptor_dinuc": HUM[:2], "donor_dinuc": HUM[-2:],
         **{f"SEQ{n}": site(a) in HEX for n, a in ASO.items()}}]
for db, name in SPECIES:
    d = json.loads((OUT / f"net{db}.json").read_text())
    recs = d[[k for k in d if k.startswith("net")][0]]
    gaps = [r for r in recs if r["type"] == "gap" and r["strand"] == "+"]
    inside = [r for r in gaps if r["tStart"] < EX[1] and r["tEnd"] > EX[0] - 1]
    if inside:
        trow.append({"assembly": db, "species": name, "status": "absent (exon in an alignment gap)"})
        continue
    near = [r for r in gaps if r["tEnd"] <= EX[0] - 1 or r["tStart"] >= EX[1]]
    if not near:
        raise SystemExit(f"no net gap near the target exon for {db}; cannot place the orthologous position")
    g = min(near, key=lambda r: min(abs(EX[0] - 1 - r["tEnd"]), abs(r["tStart"] - EX[1])))
    if g["tEnd"] <= EX[0] - 1:
        q0 = g["qEnd"] + (EX[0] - 1 - g["tEnd"])      # anchored on a gap upstream of the exon
    else:
        q0 = g["qStart"] - (g["tStart"] - (EX[0] - 1))  # anchored on a gap downstream of the exon
    f = OUT / f"seq_{db}_exon.json"
    if not f.exists():
        url = (f"https://api.genome.ucsc.edu/getData/sequence?genome={db};chrom={g['qName']};"
               f"start={q0 - 300};end={q0 + 376}")
        f.write_text(fetch(url))
        time.sleep(1)
    Q = json.loads(f.read_text())["dna"].upper()
    best = min(range(2, len(Q) - 78), key=lambda i: sum(a != b for a, b in zip(HEX, Q[i:i + 76])))
    mm = sum(a != b for a, b in zip(HEX, Q[best:best + 76]))
    QE = Q[best:best + 76]
    trow.append({"assembly": db, "species": name, "status": "present" if mm <= 10 else "no match",
                 "exon_mismatches": mm, "acceptor_dinuc": Q[best - 2:best], "donor_dinuc": Q[best + 76:best + 78],
                 "mismatch_positions": ",".join(str(k + 1) for k in range(76) if HEX[k] != QE[k]),
                 **{f"SEQ{n}": site(a) in QE for n, a in ASO.items()}})
te = pd.DataFrame(trow)
te.to_csv(RES / "species_target_exon.tsv", sep="\t", index=False)
print(te.to_string(index=False))
N["target_exon"] = {}
for rec in te.to_dict("records"):
    out = {}
    for k, v in rec.items():
        if k == "assembly" or (not isinstance(v, str) and pd.isna(v)):
            continue
        out[k] = bool(v) if isinstance(v, (bool, np.bool_)) else (int(v) if isinstance(v, (np.integer, float)) else v)
    N["target_exon"][rec["assembly"]] = out
N["aso_sites_in_human_exon"] = [n for n, a in ASO.items() if site(a) in HEX]
for db in ["rheMac10", "macFas5"]:
    r = te[te.assembly == db].iloc[0]
    N[f"{db}_exon_mismatches"] = int(r.exon_mismatches)
    N[f"{db}_donor_dinuc"] = r.donor_dinuc
    N[f"{db}_aso_sites_conserved"] = [n for n in ASO if bool(r[f"SEQ{n}"])]
json.dump(N, open(RES / "numbers_species.json", "w"), indent=1)
