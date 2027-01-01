"""Step 4: where PMIS2 RNA is made (Human Protein Atlas v26 tissue consensus nTPM and single cell type nCPM).
Outputs (results/): hpa_tissue.tsv, hpa_single_cell.tsv
"""
import pandas as pd

from common import DL, write_tsv

t = pd.read_csv(DL / "hpa" / "rna_tissue_consensus.tsv.zip", sep="\t")
t = t[t["Gene name"] == "PMIS2"].sort_values("nTPM", ascending=False)
if t.empty:
    raise SystemExit("PMIS2 absent from the HPA tissue consensus table")
write_tsv(t, "hpa_tissue.tsv")
s = pd.read_csv(DL / "hpa" / "rna_single_cell_type.tsv.zip", sep="\t")
s = s[s["Gene name"] == "PMIS2"].sort_values("nCPM", ascending=False)
write_tsv(s, "hpa_single_cell.tsv")
print(t.head(3).to_string(index=False))
print(f"tissues with nTPM > 0: {(t.nTPM > 0).sum()} of {len(t)}")
print(s.head(5).to_string(index=False))
