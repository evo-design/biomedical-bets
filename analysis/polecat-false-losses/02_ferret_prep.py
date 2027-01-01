"""Query proteins for the alignment check of the polecat loss genes (03_ferret_miniprot.sbatch).

The query set is the human MANE Select protein of every gene that TOGA calls lost (L) in the European polecat assembly
(HLmusPut1), plus 300 control genes that TOGA calls intact (I) there, drawn with a fixed seed from the sorted list of
intact genes with a MANE Select protein. Writes $DATA/polecat-false-losses/ferret/ferret.query.{faa,tsv}.
"""
import gzip

import numpy as np
import pandas as pd

from common import CLASSES, CODE, DL, load_matrix

OUT = DL / "ferret"
OUT.mkdir(parents=True, exist_ok=True)
m, W = load_matrix()
sub = W["HLmusPut1"]
sub = sub[sub >= 0]

ms = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"].copy()
ms["ensg"] = ms.Ensembl_Gene.str.split(".").str[0]
ms["ensp"] = ms.Ensembl_prot.str.split(".").str[0]
seqs, cur = {}, None
with gzip.open(DL / "mane" / "MANE.GRCh38.v1.5.ensembl_protein.faa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split()[0].split(".")[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
e2p, e2s = dict(zip(ms.ensg, ms.ensp)), dict(zip(ms.ensg, ms.symbol))

all_L = sub.index[sub == CODE["L"]].tolist()
L = [g for g in all_L if g in e2p]
I = sorted(g for g in sub.index[sub == CODE["I"]] if g in e2p)
Isel = list(np.random.default_rng(5).choice(I, 300, replace=False))
rows = []
with open(OUT / "ferret.query.faa", "w") as fo:
    for g in L + Isel:
        fo.write(f">{g}\n{seqs[e2p[g]].rstrip('*')}\n")
        rows.append(dict(gene=g, group="L_old" if g in L else "I_ctrl", ensp=e2p[g], symbol=e2s[g],
                         cls_HLmusPut1=CLASSES[sub[g]]))
pd.DataFrame(rows).to_csv(OUT / "ferret.query.tsv", sep="\t", index=False)
print(f"polecat L genes {len(all_L)}; with a MANE Select protein {len(L)}; controls {len(Isel)}")
