"""Species tree, longevity residual, and permulated trait vectors for the residue scan.

Outputs: results/scan_traits.tsv (54 species with LR, origin group, terminal branch length), results/scan_tree.nwk
(base tree), results/tree_summary.json, and results/permulations_LR.tsv (200 permulated LR vectors: Brownian motion
simulated on the tree, then the real LR values assigned by rank; seed 20261226).
"""
import json

import numpy as np
import pandas as pd
from Bio import Phylo

from common import BOW, EGL, N_PERM, PERM_SEED, RES, bm_cov, build_tree, origin_groups, traits

RES.mkdir(exist_ok=True)
tr, meta = traits()
tr = tr.dropna(subset=["LR"]).reset_index(drop=True)
tree = build_tree("base")
Phylo.write(tree, RES / "scan_tree.nwk", "newick", format_branch_length="%r")
term = {t.name: t.branch_length for t in tree.get_terminals()}
tr["group"] = origin_groups(tr)
tr["terminal_branch"] = [term[s] for s in tr.species]
tr.to_csv(RES / "scan_traits.tsv", sep="\t", index=False)

sp = list(tr.species)
V = bm_cov(tree, sp)
rng = np.random.default_rng(PERM_SEED)
sims = rng.multivariate_normal(np.zeros(len(sp)), V, size=N_PERM).T
vals = np.sort(tr.LR.values)
perm = np.zeros_like(sims)
for j in range(sims.shape[1]):
    perm[np.argsort(sims[:, j]), j] = vals
pd.DataFrame(perm, index=sp, columns=[f"perm{j + 1}" for j in range(N_PERM)]).to_csv(RES / "permulations_LR.tsv", sep="\t")

pair = tree.common_ancestor(BOW, EGL)
lr = dict(zip(tr.species, tr.LR))
summary = dict(n_species=len(sp), n_high=int((tr.LR >= 0.25).sum()), n_low=int((tr.LR <= -0.09).sum()),
               lr_bowhead=lr[BOW], lr_right_whale=lr[EGL], terminal_bowhead=term[BOW], terminal_right_whale=term[EGL],
               pair_stem=pair.branch_length, rank_bowhead=int(sp.index(BOW)) + 1,
               perm_corr_mean=float(np.mean([np.corrcoef(perm[:, j], tr.LR.values)[0, 1] for j in range(N_PERM)])), **meta)
json.dump(summary, open(RES / "tree_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
