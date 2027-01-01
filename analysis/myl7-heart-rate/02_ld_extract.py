"""Extract the UK Biobank LD submatrix (signed r) around G118S, GRCh37 7:44179406 +/- 600 kb.

Input: the PolyFun UK Biobank LD block chr7_43000001_46000001 ({.gz variant list, .npz sparse r}), which stores one
triangle with a diagonal of 0.5, so r = M + M^T. Output (intermediate, not published):
DATA/myl7-heart-rate/work/ukbld_pm600kb.npz and ukbld_pm600kb_variants.tsv. Runs through SLURM (peak about 3 GB; the full block is loaded once).
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import D, WORK, G118S

pre = D / "ukbld" / "chr7_43000001_46000001"
snps = pd.read_csv(str(pre) + ".gz", sep="\t")
R = sp.load_npz(str(pre) + ".npz").tocsr()
print("LD block:", len(snps), "variants; matrix", R.shape, R.nnz, "non-zeros", flush=True)
P19 = G118S["pos19"]
keep = np.where((snps.position >= P19 - 600000) & (snps.position <= P19 + 600000))[0]
sub = R[keep][:, keep].toarray().astype(np.float64)
if not (np.allclose(np.tril(sub, -1), 0) or np.allclose(np.triu(sub, 1), 0)):
    raise SystemExit("LD block is not stored as one triangle; refusing to symmetrise")
sub = sub + sub.T
dg = sub.diagonal()
if not np.allclose(dg, 1.0, atol=1e-3):
    raise SystemExit(f"diagonal after symmetrising is not 1 (range {dg.min()} to {dg.max()})")
s = snps.iloc[keep].reset_index(drop=True)
WORK.mkdir(parents=True, exist_ok=True)
np.savez_compressed(WORK / "ukbld_pm600kb.npz", R=sub.astype(np.float32))
s.to_csv(WORK / "ukbld_pm600kb_variants.tsv", sep="\t", index=False)
ix = s.index[(s.position == P19)].tolist()
print("variants kept:", len(s), "; G118S rows:", s.loc[ix].to_string() if ix else "ABSENT", flush=True)
if not ix:
    raise SystemExit("G118S is not in the LD panel")
