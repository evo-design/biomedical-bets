"""Step 03. Exon sets.
  regime:   mammal-wide 2023 pos12 mean >= 4 and primate 2023 pos12 mean <= 0.15 (exons with pos12 coverage >= 80% in both)
  matched:  for each regime exon, 10 non-regime exons with mammal-wide pos12 mean >= 4 from the same stratum of exon length
            quintile x GC quintile x expression quintile (gene max GTEx nTPM; genes without a value form a sixth bin),
            drawn without replacement (seed 34)
  controls for genuine primate relaxation: all exons of seven genes with documented rapid coding evolution in primates
            (TRIM5, PRM1, PRM2, BST2, MX2, EIF2AK2, SAMHD1), and 300 random exons that are fast in both tracks
            (mammal-wide pos12 mean <= 1 and primate pos12 mean <= 0.15)
Writes DATA/.../sets.tsv.gz and the BLAST query FASTA."""
import numpy as np, pandas as pd, pysam
from common import OWN, HG38, REGIME_MAM, REGIME_PRIM, SEED

ex = pd.read_csv(OWN / "exons.tsv.gz", sep="\t")
for n in ["prim2023", "mam2023"]:
    ex = ex.merge(pd.read_csv(OWN / f"scores_{n}.tsv.gz", sep="\t"), on="exon_id")
sc = ex[(ex.prim2023_cov12 >= 0.8) & (ex.mam2023_cov12 >= 0.8)].copy()
sc["regime"] = (sc.mam2023_p12 >= REGIME_MAM) & (sc.prim2023_p12 <= REGIME_PRIM)
R = sc[sc.regime]
print("03_sets: scored exons", len(sc), "genes", sc.gene_id.nunique(), "| regime", len(R), "exons in", R.gene_id.nunique(),
      "genes | all-base rule", int(((sc.mam2023_all >= REGIME_MAM) & (sc.prim2023_all <= REGIME_PRIM)).sum()))

rng = np.random.default_rng(SEED)
pool = sc[(sc.mam2023_p12 >= REGIME_MAM) & (~sc.regime)].copy()
qbins = lambda ref: pd.qcut(ref, 5, retbins=True, duplicates="drop")[1]
for col in ["length", "gc"]:
    b = qbins(pool[col]); b[0], b[-1] = -np.inf, np.inf
    sc[col + "_bin"] = pd.cut(sc[col], b, labels=False)
b = qbins(pool.expr_max_ntpm.dropna()); b[0], b[-1] = -np.inf, np.inf
sc["expr_bin"] = pd.cut(sc.expr_max_ntpm, b, labels=False).fillna(5).astype(int)
pool = sc[(sc.mam2023_p12 >= REGIME_MAM) & (~sc.regime)]
used, matched, nfill = set(), [], 0
for r in sc[sc.regime].sample(frac=1, random_state=SEED).itertuples():
    cand = pool[(pool.length_bin == r.length_bin) & (pool.gc_bin == r.gc_bin) & (pool.expr_bin == r.expr_bin)]
    cand = cand[~cand.exon_id.isin(used)]
    pick = list(cand.exon_id.values[rng.permutation(len(cand))[:10]])
    if len(pick) < 10:
        nfill += 1
        c2 = pool[(pool.length_bin == r.length_bin) & (pool.gc_bin == r.gc_bin)]
        c2 = c2[~c2.exon_id.isin(used) & ~c2.exon_id.isin(pick)]
        pick += list(c2.exon_id.values[rng.permutation(len(c2))[:10 - len(pick)]])
    used.update(pick); matched += pick
sc["matched"] = sc.exon_id.isin(set(matched))
print("03_sets: matched", int(sc.matched.sum()), "| regime exons needing a fill from length x GC only", nfill)
named = ["TRIM5", "PRM1", "PRM2", "BST2", "MX2", "EIF2AK2", "SAMHD1"]
sc["pc_named"] = sc.gene_name.isin(named)
dd_pool = sc[(sc.mam2023_p12 <= 1.0) & (sc.prim2023_p12 <= REGIME_PRIM)]
sc["pc_dd"] = sc.exon_id.isin(set(dd_pool.sample(n=min(300, len(dd_pool)), random_state=SEED).exon_id))
print("03_sets: named control exons", int(sc.pc_named.sum()), "| fast-exon control pool", len(dd_pool), "sampled", int(sc.pc_dd.sum()))
for col in ["length", "gc", "expr_max_ntpm", "mam2023_p12"]:
    print(f"   balance {col}: regime median {sc.loc[sc.regime, col].median():.3f}, matched {sc.loc[sc.matched, col].median():.3f}")
sc.drop(columns=[c for c in sc.columns if c.endswith("_all") or c.endswith("_cov12")]).to_csv(OWN / "sets.tsv.gz", sep="\t", index=False)
q = sc[sc.regime | sc.matched | sc.pc_named | sc.pc_dd]
fa = pysam.FastaFile(str(HG38))
(OWN / "blast").mkdir(exist_ok=True)
with open(OWN / "blast" / "queries.fa", "w") as fh:
    for i, r in enumerate(q.itertuples()):
        fh.write(f">q{i}\n{fa.fetch(r.chrom, r.start - 1, r.end).upper()}\n")
pd.DataFrame({"qid": [f"q{i}" for i in range(len(q))], "exon_id": q.exon_id.values}).to_csv(OWN / "blast" / "qmap.tsv", sep="\t", index=False)
print("03_sets: BLAST queries", len(q))
