"""Step 6: where the two ADH1A alleles sit in the gene and the protein.

From the GENCODE v44 annotation, the MANE Select transcript of ADH1A (minus strand): exon coordinates, the length of
exon 7, the intronic position of rs28364331 relative to the exon-7 donor, the codon hit by rs138883026 (checked
against the hg38 reference), and the junction that joins exon 6 to exon 8. From UniProt P07327, the residues
annotated as NAD(+) binding sites around residue 294. From Ensembl (REST, Compara), the mouse orthologs of ADH1A,
ADH1B, and ADH1C. From the Human Protein Atlas consensus tissue RNA, the tissues with the most ADH1A RNA.
Output: results/gene.json.
"""
import gzip
import json
import re
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from pyfaidx import Fasta  # noqa: E402
from common import DL, GLY294, PUBLIC, RES, SPLICE  # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def main():
    exons, cds, tid = [], [], None
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        for ln in f:
            if ln.startswith("#") or 'gene_name "ADH1A";' not in ln or "MANE_Select" not in ln:
                continue
            x = ln.split("\t")
            if x[2] == "exon":
                n = int(re.search(r'exon_number (\d+)', x[8]).group(1))
                exons.append((n, int(x[3]), int(x[4])))
                tid = re.search(r'transcript_id "([^"]+)"', x[8]).group(1)
            elif x[2] == "CDS":
                cds.append((int(x[3]), int(x[4])))
    if not exons or not cds:
        raise SystemExit("ADH1A MANE Select transcript not found in the GENCODE v44 annotation")
    exons.sort()
    ex = {n: (s, e) for n, s, e in exons}
    s7, e7 = ex[7]
    len7 = e7 - s7 + 1
    # minus strand: the donor of exon 7 is its lowest coordinate; intron position +k is s7 - k
    splice_pos = SPLICE[2]
    donor_offset = s7 - splice_pos
    # CDS walk on the minus strand: coding positions from the highest coordinate down
    coding = [p for s, e in sorted(cds, key=lambda t: -t[1]) for p in range(e, s - 1, -1)]
    gpos = GLY294[2]
    i = coding.index(gpos)
    codon_no = i // 3 + 1
    cpos = coding[(codon_no - 1) * 3:(codon_no - 1) * 3 + 3]
    fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
    ref_codon = "".join(fa["chr4"][p - 1].translate(COMP) for p in cpos)
    alt_codon = "".join((GLY294[3] if p == gpos else fa["chr4"][p - 1]).translate(COMP) for p in cpos)
    ref_plus = fa["chr4"][gpos - 1]
    up = json.load(open(DL / "uniprot" / "uniprot_P07327.json"))
    seq = up["sequence"]["value"]
    nad = sorted(int(f["location"]["start"]["value"]) for f in up["features"]
                 if f["type"] == "Binding site" and (f.get("ligand") or {}).get("name") == "NAD(+)")
    out = dict(
        transcript=tid, n_exons=len(exons), exons={str(n): [s, e] for n, s, e in exons},
        exon7_len=len7, exon7_len_mod3=len7 % 3, splice_allele_donor_offset=donor_offset,
        gly_codon_number=codon_no, gly_codon_exon=[n for n, s, e in exons if s <= gpos <= e][0],
        gly_ref_plus_base=ref_plus, gly_other_allele=GLY294[4], ref_codon=ref_codon, alt_codon=alt_codon,
        ref_aa=CODON[ref_codon], alt_aa=CODON[alt_codon],
        uniprot_residue=seq[codon_no - 1], uniprot_context=seq[codon_no - 4:codon_no + 3],
        uniprot_version=up.get("entryAudit", {}).get("entryVersion"),
        nad_sites=nad, nad_flanking=[r for r in nad if abs(r - codon_no) == 1],
        skip_junction=[ex[8][1], ex[6][0]],
    )
    # mouse orthologs of the three human class I genes (Ensembl REST, Compara)
    orth = {}
    for g in ("ADH1A", "ADH1B", "ADH1C"):
        d = json.load(open(DL / "ensembl" / f"homology_{g}_mouse.json"))
        hs = d["data"][0]["homologies"]
        if not hs:
            raise SystemExit(f"no mouse ortholog listed for {g}")
        orth[g] = [dict(type=h["type"], mouse=h["target"]["id"], perc_id=h["target"]["perc_id"]) for h in hs]
    out["mouse_orthologs"] = orth
    out["ensembl_release"] = json.load(open(DL / "ensembl" / "rest_data_release.json"))["releases"][0]
    # tissue RNA (Human Protein Atlas consensus nTPM)
    with zipfile.ZipFile(PUBLIC / "data" / "hpa" / "rna_tissue_consensus.tsv.zip") as z:
        with z.open("rna_tissue_consensus.tsv") as f:
            hpa = pd.read_csv(f, sep="\t")
    h = hpa[hpa["Gene name"] == "ADH1A"].sort_values(["nTPM", "Tissue"], ascending=[False, True])
    out["hpa_top"] = [[r.Tissue, float(r.nTPM)] for r in h.head(3).itertuples()]
    out["hpa_liver_over_next"] = float(h.iloc[0]["nTPM"] / h.iloc[1]["nTPM"])
    if out["ref_aa"] != "G" or out["alt_aa"] != "W" or out["uniprot_residue"] != "G":
        raise SystemExit(f"codon check failed: {out}")
    with open(RES / "gene.json", "w") as fo:
        json.dump(out, fo, indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
