"""Mass-spectrometry peptides at the DMBT1 C-termini (UniProt proteomics mappings of PeptideAtlas and ProteomicsDB).

Human Q9UGM3: peptides in the last 60 residues and those ending at the annotated C-terminus (R2413, the end of the
exon read without the tail). Mouse Q60997: peptides spanning the join between the terminal exon and the tail (the
last residue before the join, 2030, is located from the exon and join translations written by 05_frame.py). Also
computes the average mass of the 29 C-terminal residues of human DMBT1, to compare with a published 3,335 Da
C-terminal peptide. Writes results/peptides.tsv and results/peptides_summary.tsv.
"""
import json

import pandas as pd
from Bio.SeqUtils import molecular_weight

from common import D, RES

# Mouse join: the last residue encoded by the terminal exon, found by matching the exon's last 10 residues and the
# first 10 residues after the join (results/frame_human_mouse.tsv from 05_frame.py) in the Q60997 sequence.
fr = pd.read_csv(RES / "frame_human_mouse.tsv", sep="\t").set_index("species")
MOUSE_MOTIF = fr.loc["mouse", "exon_aa_last10"] + fr.loc["mouse", "join_peptide"][:10]

rows, summ = [], []
for acc in ("Q9UGM3", "Q60997"):
    d = json.loads((D / "proteomics" / f"proteomics_{acc}.json").read_text())[0]
    L = len(d["sequence"])
    junction = None
    if acc == "Q60997":
        assert d["sequence"].count(MOUSE_MOTIF) == 1, MOUSE_MOTIF
        junction = d["sequence"].index(MOUSE_MOTIF) + 10   # 1-based number of the last residue before the join
        print("mouse join after residue", junction)
    for f in d["features"]:
        b, e = int(f["begin"]), int(f["end"])
        nobs = sum(int(ev["source"].get("properties", {}).get("Times of observations", 0) or 0)
                   for ev in f.get("evidences", []))
        rows.append(dict(acc=acc, length=L, begin=b, end=e, peptide=f["peptide"],
                         sources=";".join(sorted({ev["source"]["name"] for ev in f.get("evidences", [])})),
                         peptideatlas_observations=nobs, ends_at_c_terminus=e == L, within_last_60=e > L - 60,
                         spans_tail_join=junction is not None and b <= junction and e >= junction + 1))
    x = pd.DataFrame([r for r in rows if r["acc"] == acc])
    summ.append(dict(acc=acc, length=L, peptides=len(x), within_last_60=int(x.within_last_60.sum()),
                     ending_at_c_terminus=int(x.ends_at_c_terminus.sum()), spanning_tail_join=int(x.spans_tail_join.sum()),
                     c_terminal_29mer=d["sequence"][-29:] if acc == "Q9UGM3" else "",
                     c_terminal_29mer_avg_mass=round(molecular_weight(d["sequence"][-29:], seq_type="protein"), 1)
                     if acc == "Q9UGM3" else float("nan")))
pd.DataFrame(rows).sort_values(["acc", "begin", "end", "peptide"]).to_csv(RES / "peptides.tsv", sep="\t", index=False)
s = pd.DataFrame(summ)
s.to_csv(RES / "peptides_summary.tsv", sep="\t", index=False)
print(s.T.to_string())
