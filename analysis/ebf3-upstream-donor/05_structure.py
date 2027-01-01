"""Structure context for residues 252-260 (GTAPSYLEN), the segment the upstream donor removes.

  AlphaFold DB model AF-Q9H4W6-F1 (v6): per-residue pLDDT (B-factor of the C-alpha atom). The model is of UniProt
  Q9H4W6 (596 residues), in which GTAPSYLEN also sits at residues 252-260 (checked below).
  PDB 3MLP (mouse Ebf1 DNA-binding domain, IPT/TIG, and HLH, bound to DNA): the construct's sequence at the
  equivalent position, compared with mouse Ebf1 isoforms with and without the segment (UniProt Q07802, Q07802-2).
Writes results/alphafold_plddt.tsv and results/segment_sequences.tsv.
"""
import shlex

from common import STRUCT, RES, SEGMENT

RES.mkdir(parents=True, exist_ok=True)


def atom_site(path):
    """Yield dicts of _atom_site records from an mmCIF file."""
    cols, rows, in_loop = [], [], False
    with open(path) as f:
        for line in f:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".", 1)[1])
                in_loop = True
                continue
            if in_loop:
                if line.startswith(("#", "loop_", "_")):
                    if rows:
                        break
                    continue
                rows.append(dict(zip(cols, shlex.split(line))))
    return rows


def fasta(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


af = [r for r in atom_site(STRUCT / "AF-Q9H4W6-F1-model_v6.cif") if r["label_atom_id"] == "CA"]
seq = fasta(STRUCT / "Q9H4W6.fasta")
with open(RES / "alphafold_plddt.tsv", "w") as o:
    o.write("residue\taa\tplddt\n")
    for r in af:
        i = int(r["label_seq_id"])
        o.write(f"{i}\t{seq[i - 1]}\t{float(r['B_iso_or_equiv']):.2f}\n")
seg = seq[SEGMENT[0] - 1:SEGMENT[1]]
if seg != "GTAPSYLEN":
    raise SystemExit(f"unexpected segment {seg}")

# 3MLP entity sequence
txt = open(STRUCT / "3MLP.cif").read()
blk = txt.split("_entity_poly.pdbx_seq_one_letter_code_can")[1].split(";")[1]
mlp = "".join(blk.split())
rows = [("EBF3 MANE / UniProt Q9H4W6", seq), ("mouse Ebf1 Q07802 (long)", fasta(STRUCT / "Q07802.fasta")),
        ("mouse Ebf1 Q07802-2 (short)", fasta(STRUCT / "Q07802-2.fasta")), ("PDB 3MLP construct", mlp)]
with open(RES / "segment_sequences.tsv", "w") as o:
    o.write("sequence\tlength\tafter_RRLDPSE_to_ATPCIK\n")
    for name, s in rows:
        i = s.find("RRLDPSE")
        j = s.find("ATPCIK", i)
        if i < 0 or j < 0:
            raise SystemExit(f"flanking motifs not found in {name}")
        o.write(f"{name}\t{len(s)}\t{s[i + 7:j] or '-'}\n")
print(open(RES / "segment_sequences.tsv").read())
