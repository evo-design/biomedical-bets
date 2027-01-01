"""Step 02. Junction numerators and denominators for the step-01 junction set (plus the SON junctions) in one recount3
project.

Usage: python 02_extract.py <PROJECT> [<PROJECT> ...]
Output: $BB_DATA/poison-exon-dosage/counts/<PROJECT>.npz with NUM and DEN (junctions x runs), rail_id, and jid.
The CCLE project (SRP186687, a 1.5 GB MatrixMarket file) needs about 12 GB of memory and 20 minutes.
"""
import sys

import numpy as np
import pandas as pd

from common import BIG, RES, SON, junction_counts, jid


def junction_set():
    T = pd.read_csv(RES / "nmd_junctions.tsv", sep="\t", usecols=["chrom", "s", "e", "strand", "set", "gene"])
    extra = pd.DataFrame([{"chrom": SON["chrom"], "s": SON[k][0], "e": SON[k][1], "strand": SON["strand"],
                           "set": "SON", "gene": "SON"} for k in ("skip", "exit", "entry_short", "entry_long")])
    extra = extra[~jid(extra).isin(set(jid(T)))]
    return pd.concat([T, extra], ignore_index=True)


def main(projects):
    out = BIG / "counts"
    out.mkdir(parents=True, exist_ok=True)
    J = junction_set()
    for p in projects:
        Jf, NUM, DEN, rail = junction_counts(p, J)
        np.savez_compressed(out / f"{p}.npz", NUM=NUM.astype(np.float32), DEN=DEN.astype(np.float32),
                            rail_id=rail, jid=jid(Jf).to_numpy().astype(str), found=Jf.found.to_numpy())
        print(f"{p}: {Jf.found.sum()} of {len(Jf)} junctions present; {NUM.shape[1]} runs; "
              f"SON exit reads {NUM[(jid(Jf) == 'chr21:33572631-33573307:+').to_numpy()].sum():.0f}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
