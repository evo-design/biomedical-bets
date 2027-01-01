"""Leave-one-collection-out check for the CELLxGENE Census adult-nuclei ranking.

For each CELLxGENE collection that contributes brain endothelial pseudo-bulks, drop every pseudo-bulk from that
collection (brain and peripheral), pool the remaining pseudo-bulks per donor and tissue as 06_census_pb.py does, and
recompute the brain median over donors, the highest peripheral tissue median (tissues with >= 3 donors, skipping
tissues that did not measure a gene), and ZIP10's rank among union surface genes by abundance and by the composite
score, exactly as 07_rank.py scores them. The first row, with nothing left out, reproduces 07_rank.py.
"""
import numpy as np
import pandas as pd

from common import INTER, RES, ZIP10, RANK_EXCLUDE, load_universe, surface_genes, rank_desc, donor_units, pool, \
    write_tsv, write_json

MIN_PB_TISSUE = 3


def ranks(pbs, X, genes):
    units, P = donor_units(pbs)
    U = pool(P, X, pbs["raw_sum"].to_numpy(float))
    brain = (units["klass"] == "brain").to_numpy()
    bmed = np.nanmedian(U[brain], axis=0)
    tis = units.loc[units["klass"] == "peripheral", "tissue_general"].value_counts()
    tis = tis[tis >= MIN_PB_TISSUE].index
    meds = pd.DataFrame({t: np.nanmedian(U[(units["tissue_general"] == t).to_numpy()], axis=0) for t in sorted(tis)},
                        index=genes)
    pmax = meds.max(axis=1)          # skips tissues that did not measure the gene, as in 06_census_pb.py
    a = pd.Series(bmed, index=genes)
    a = a[a.index.isin(SURF)].dropna()
    sel = np.log2((a + 0.1) / (pmax.reindex(a.index) + 0.1))
    comp = ((a.rank(pct=True, method="average") + sel.rank(pct=True, method="average")) / 2).dropna()
    return int(rank_desc(a)[ZIP10]), int(rank_desc(comp)[ZIP10]), len(a), len(comp), int(brain.sum())


SURF = surface_genes(load_universe(), "union") - RANK_EXCLUDE


def main():
    pbs = pd.read_csv(INTER / "census_pb.tsv", sep="\t", dtype={"donor_id": str})
    X = np.load(INTER / "census_pb_cp10k.npy")
    genes = pd.read_csv(INTER / "census_genes.tsv", sep="\t")["symbol"].to_numpy()
    sel = ((pbs["kind"] == "endothelial") & (pbs["suspension_type"] == "nucleus") & (pbs["stage"] == "adult")).to_numpy()
    pbs, X = pbs[sel].reset_index(drop=True), X[sel]
    rows = []
    a0, c0, na0, nc0, d0 = ranks(pbs, X, genes)
    rows.append({"left_out": "(none)", "n_brain_pb_left_out": 0, "n_brain_donors": d0, "zip10_rank_abundance": a0,
                 "zip10_rank_composite": c0, "n_genes_abundance": na0, "n_genes_composite": nc0})
    colls = sorted(pbs.loc[pbs["klass"] == "brain", "collection_name"].dropna().unique())
    for cname in colls:
        keep = (pbs["collection_name"] != cname).to_numpy()
        nb = int(((pbs["collection_name"] == cname) & (pbs["klass"] == "brain")).sum())
        a, c, na, nc, d = ranks(pbs[keep].reset_index(drop=True), X[keep], genes)
        rows.append({"left_out": cname, "n_brain_pb_left_out": nb, "n_brain_donors": d, "zip10_rank_abundance": a,
                     "zip10_rank_composite": c, "n_genes_abundance": na, "n_genes_composite": nc})
    t = pd.DataFrame(rows)
    write_tsv(t, RES / "census_leave_one_collection_out.tsv")
    lo = t.iloc[1:]
    r7 = pd.read_csv(RES / "rank_robustness.tsv", sep="\t").query("dataset == 'census_nuc' and surface_set == 'union'")
    r7 = r7.set_index("score")
    if (a0, c0, na0, nc0) != (int(r7.loc["abundance", "zip10_rank"]), int(r7.loc["composite_max", "zip10_rank"]),
                              int(r7.loc["abundance", "n_genes"]), int(r7.loc["composite_max", "n_genes"])):
        raise SystemExit(f"leave-nothing-out row {(a0, c0, na0, nc0)} does not reproduce 07_rank.py")
    n = {"n_collections": len(lo),
         "abundance_rank_range": [int(lo.zip10_rank_abundance.min()), int(lo.zip10_rank_abundance.max())],
         "composite_rank_range": [int(lo.zip10_rank_composite.min()), int(lo.zip10_rank_composite.max())]}
    write_json(n, RES / "n07b_leaveout.json")
    print(t.to_string())
    print(n)


if __name__ == "__main__":
    main()
