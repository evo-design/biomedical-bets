"""Assay-matched comparison of microglia with peripheral myeloid cells in the CELLxGENE Census (release 2025-11-08).

Input: the cached pull of 00_census_pull.py (DATA/rasgef1c-microglia/census/: cells.tsv.gz, genes.tsv, counts.npz).
A pseudobulk group is dataset x cell type x suspension type (cell or nucleus) x tissue_general x tissue_type x disease,
with at least 50 sampled cells; its level of a gene is the summed raw counts over the summed total counts of its cells,
in counts per million (CPM). Microglia are cells labelled "microglial cell". Peripheral groups are myeloid groups
(common.myeloid_group) outside the central nervous system (tissue_general other than brain, spinal cord, central
nervous system and cerebrospinal fluid); CNS border macrophages (perivascular, meningeal, choroid plexus,
central nervous system macrophages) and other microglial labels are excluded from both sides.
Main comparison (normal tissue, tissue_type "tissue"), within each suspension type: (microglia median + 0.5) /
(highest peripheral group median + 0.5), where a group median is the median over that group's pseudobulks; 95%
intervals from 2,000 bootstrap resamples of pseudobulks within each group (seed 7).
Outputs (results/): census_pseudobulk.tsv, census_matched_ratios.tsv, census_group_medians.tsv,
census_nucleus_inflation.tsv, census_inflamed.tsv, census_inflamed_background.tsv, census_culture.tsv,
census_within_dataset.tsv, census_cns_border.tsv.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import CENSUS, RES, MIN_CELLS, PSEUDO, SEED, PERIPHERAL, MONO_MAC, myeloid_group

KEY = ["dataset_id", "cell_type", "suspension_type", "tissue_general", "tissue_type", "disease"]
RATIO_GENES = ["RASGEF1C", "TREM2", "CD33", "SIGLEC11", "P2RY12", "CX3CR1", "CSF1R", "AIF1", "DPYD", "PLXDC2"]
CNS = {"brain", "spinal cord", "central nervous system", "cerebrospinal fluid"}
NBOOT = 2000


def load():
    if not (CENSUS / "DONE").exists():
        raise SystemExit(f"Census pull missing: run 00_census_pull.py first ({CENSUS})")
    cells = pd.read_csv(CENSUS / "cells.tsv.gz", sep="\t", usecols=KEY + ["donor_id", "raw_sum"],
                        dtype={**{k: "category" for k in KEY + ["donor_id"]}, "raw_sum": float}, keep_default_na=False)
    genes = pd.read_csv(CENSUS / "genes.tsv", sep="\t")
    M = sp.load_npz(CENSUS / "counts.npz").tocsr()
    if M.shape != (len(cells), len(genes)):
        raise SystemExit("counts and cell table do not match")
    return cells, genes.feature_name.tolist(), M


def pseudobulk(cells, genes, M):
    grp = cells.groupby(KEY, observed=True, sort=True)
    gid = grp.ngroup().to_numpy()
    uniq = grp.size().index
    G = len(uniq)
    P = sp.csr_matrix((np.ones(len(cells)), (gid, np.arange(len(cells)))), shape=(G, len(cells)))
    sums = np.asarray((P @ M).todense())
    tot = np.bincount(gid, weights=cells.raw_sum.to_numpy(float), minlength=G)
    pb = uniq.to_frame(index=False)
    for k in KEY:
        pb[k] = pb[k].astype(str)
    pb["n_cells"] = np.bincount(gid, minlength=G)
    pb["n_donors"] = cells.groupby(gid).donor_id.nunique().reindex(range(G)).to_numpy()
    pb["total_counts"] = tot
    for j, g in enumerate(genes):
        pb[g] = sums[:, j] / tot * 1e6
    pb["group"] = pb.cell_type.map(myeloid_group)
    pb["cns_tissue"] = pb.tissue_general.isin(CNS)
    pb["side"] = np.where(pb.group == "microglia", "microglia",
                          np.where(pb.group.isin(PERIPHERAL) & ~pb.cns_tissue, "peripheral", "excluded"))
    return pb.sort_values(KEY).reset_index(drop=True)


def ratio_table(s, groups_allowed, label, rng):
    rows, med_rows = [], []
    for susp in ["cell", "nucleus"]:
        ss = s[s.suspension_type == susp]
        mg = ss[ss.side == "microglia"]
        per = ss[(ss.side == "peripheral") & ss.group.isin(groups_allowed)]
        if mg.empty or per.empty:
            raise SystemExit(f"{label} {susp}: microglia n={len(mg)}, peripheral n={len(per)}")
        gm = per.groupby("group")[RATIO_GENES].median()
        for grp, q in per.groupby("group"):
            med_rows.append(dict(comparison=label, suspension=susp, group=grp, n_pseudobulks=len(q),
                                 n_datasets=q.dataset_id.nunique(), n_cells=int(q.n_cells.sum()),
                                 **{f"{g}_median": q[g].median() for g in RATIO_GENES}))
        med_rows.append(dict(comparison=label, suspension=susp, group="microglia", n_pseudobulks=len(mg),
                             n_datasets=mg.dataset_id.nunique(), n_cells=int(mg.n_cells.sum()),
                             **{f"{g}_median": mg[g].median() for g in RATIO_GENES}))
        groups = {k: q for k, q in per.groupby("group")}
        for g in RATIO_GENES:
            mv = mg[g].to_numpy()
            pv = {k: q[g].to_numpy() for k, q in groups.items()}
            ratio = (np.median(mv) + PSEUDO) / (gm[g].max() + PSEUDO)
            boot = np.empty(NBOOT)
            for b in range(NBOOT):
                m_b = np.median(rng.choice(mv, len(mv)))
                p_b = max(np.median(rng.choice(v, len(v))) for v in pv.values())
                boot[b] = (m_b + PSEUDO) / (p_b + PSEUDO)
            rows.append(dict(comparison=label, suspension=susp, gene=g, microglia_median=np.median(mv),
                             n_microglia_pseudobulks=len(mv), n_microglia_datasets=mg.dataset_id.nunique(),
                             n_microglia_cells=int(mg.n_cells.sum()),
                             worst_group=gm[g].idxmax(), worst_median=gm[g].max(), ratio=ratio,
                             ci_low=np.percentile(boot, 2.5), ci_high=np.percentile(boot, 97.5),
                             n_peripheral_pseudobulks=len(per), n_peripheral_datasets=per.dataset_id.nunique(),
                             n_peripheral_cells=int(per.n_cells.sum())))
    return rows, med_rows


def main():
    cells, genes, M = load()
    print(f"cells {len(cells)}, genes {len(genes)}", flush=True)
    pb = pseudobulk(cells, genes, M)
    pb = pb[pb.n_cells >= MIN_CELLS].reset_index(drop=True)
    RES.mkdir(exist_ok=True)
    keep = KEY + ["n_cells", "n_donors", "total_counts", "group", "side"] + genes
    pb[keep].to_csv(RES / "census_pseudobulk.tsv", sep="\t", index=False, float_format="%.5g")
    print("pseudobulks with >= 50 cells:", len(pb), flush=True)

    rng = np.random.default_rng(SEED)
    normal = pb[(pb.disease == "normal") & (pb.tissue_type == "tissue")]
    r1, m1 = ratio_table(normal, PERIPHERAL, "all peripheral myeloid", rng)
    r2, m2 = ratio_table(normal, MONO_MAC, "monocytes and macrophages", rng)
    R = pd.DataFrame(r1 + r2)
    R.to_csv(RES / "census_matched_ratios.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(m1 + m2).to_csv(RES / "census_group_medians.tsv", sep="\t", index=False, float_format="%.6g")
    print(R[["comparison", "suspension", "gene", "microglia_median", "worst_group", "worst_median", "ratio", "ci_low",
             "ci_high"]].round(3).to_string(), flush=True)

    # nuclear capture inflation in peripheral monocytes and macrophages (normal tissue)
    pm = normal[(normal.side == "peripheral") & normal.group.isin(MONO_MAC)]
    infl = []
    for g in genes:
        a = pm[pm.suspension_type == "nucleus"][g].median()
        b = pm[pm.suspension_type == "cell"][g].median()
        infl.append(dict(gene=g, nucleus_median=a, cell_median=b, nucleus_over_cell=(a + PSEUDO) / (b + PSEUDO),
                         n_nucleus=int((pm.suspension_type == "nucleus").sum()), n_cell=int((pm.suspension_type == "cell").sum())))
    infl = pd.DataFrame(infl).sort_values(["nucleus_over_cell", "gene"], ascending=[False, True])
    infl.to_csv(RES / "census_nucleus_inflation.tsv", sep="\t", index=False, float_format="%.6g")
    print(infl.round(3).to_string(), flush=True)

    # inflamed or diseased peripheral monocytes and macrophages, and microglia in disease
    tis = pb[pb.tissue_type == "tissue"]
    rows = []
    for (susp, side, dis), q in tis[tis.side.isin(["microglia", "peripheral"])].groupby(["suspension_type", "side", "disease"]):
        if side == "peripheral":
            q = q[q.group.isin(MONO_MAC)]
            if q.empty:
                continue
        rows.append(dict(suspension=susp, side=side, disease=dis, n_pseudobulks=len(q), n_datasets=q.dataset_id.nunique(),
                         n_cells=int(q.n_cells.sum()), RASGEF1C_median=q.RASGEF1C.median(), RASGEF1C_max=q.RASGEF1C.max(),
                         TREM2_median=q.TREM2.median(), CD33_median=q.CD33.median()))
    inf = pd.DataFrame(rows).sort_values(["suspension", "side", "disease"])
    inf.to_csv(RES / "census_inflamed.tsv", sep="\t", index=False, float_format="%.6g")
    print(inf.round(3).to_string(), flush=True)

    # background check for diseased tissue: within each dataset and disease (single cells, tissue), monocytes and
    # macrophages against plasmacytoid dendritic cells and neutrophils, which carry little RASGEF1C in the atlas
    sc = tis[(tis.suspension_type == "cell") & (tis.side == "peripheral")]
    ctl_ct = sc.cell_type.str.contains("plasmacytoid") | (sc.group == "neutrophil")
    rows = []
    for (ds, dis), q in sc.groupby(["dataset_id", "disease"]):
        mm, cc = q[q.group.isin(MONO_MAC)], q[ctl_ct.loc[q.index]]
        if mm.empty:
            continue
        rows.append(dict(dataset_id=ds, disease=dis, n_monomac=len(mm), monomac_RASGEF1C_median=mm.RASGEF1C.median(),
                         n_control=len(cc), control_RASGEF1C_median=cc.RASGEF1C.median() if len(cc) else np.nan))
    pd.DataFrame(rows).sort_values(["dataset_id", "disease"]).to_csv(
        RES / "census_inflamed_background.tsv", sep="\t", index=False, float_format="%.6g")

    # microglia by tissue type (tissue, organoid, cell culture)
    cul = pb[pb.group.isin(["microglia", "microglia (other label)"])]
    cul = cul.groupby(["suspension_type", "tissue_type", "cell_type"]).agg(
        n_pseudobulks=("RASGEF1C", "size"), n_datasets=("dataset_id", "nunique"), n_cells=("n_cells", "sum"),
        RASGEF1C_median=("RASGEF1C", "median"), P2RY12_median=("P2RY12", "median"), CX3CR1_median=("CX3CR1", "median"),
        AIF1_median=("AIF1", "median")).reset_index()
    cul.to_csv(RES / "census_culture.tsv", sep="\t", index=False, float_format="%.6g")
    print(cul.round(2).to_string(), flush=True)

    # CNS border macrophages and monocytes or macrophages from CNS tissue or cerebrospinal fluid, for comparison only:
    # normal tissue, and separately any disease
    cb = tis[tis.group.eq("CNS border macrophage") | (tis.cns_tissue & tis.group.isin(MONO_MAC))]
    cb = cb.assign(condition=np.where(cb.disease == "normal", "normal", "disease"))
    # the generic label "central nervous system macrophage" is kept apart: it can also be given to microglia
    cb = cb.assign(kind=np.select([cb.cell_type == "central nervous system macrophage", cb.group == "CNS border macrophage",
                                   cb.tissue_general == "cerebrospinal fluid"],
                                  ["generic CNS macrophage label", "border macrophage",
                                   "monocyte or macrophage in cerebrospinal fluid"],
                                  "monocyte or macrophage in CNS tissue"))
    cb = cb.groupby(["suspension_type", "condition", "kind"]).agg(
        n_pseudobulks=("RASGEF1C", "size"), n_datasets=("dataset_id", "nunique"), n_cells=("n_cells", "sum"),
        RASGEF1C_median=("RASGEF1C", "median"), P2RY12_median=("P2RY12", "median"),
        TREM2_median=("TREM2", "median")).reset_index()
    cb.to_csv(RES / "census_cns_border.tsv", sep="\t", index=False, float_format="%.6g")
    print(cb.round(2).to_string(), flush=True)

    # datasets holding both microglia and peripheral monocytes or macrophages in the same suspension type
    wd = []
    for (ds, susp), q in normal.groupby(["dataset_id", "suspension_type"]):
        mg = q[q.side == "microglia"]
        per = q[(q.side == "peripheral") & q.group.isin(MONO_MAC)]
        if mg.empty or per.empty:
            continue
        mgv = (mg.RASGEF1C * mg.total_counts).sum() / mg.total_counts.sum()  # pooled CPM of all microglia
        for _, r in per.iterrows():
            wd.append(dict(dataset_id=ds, suspension=susp, microglia_cells=int(mg.n_cells.sum()),
                           microglia_RASGEF1C=mgv, other_cell_type=r.cell_type, other_group=r.group,
                           other_tissue=r.tissue_general, other_cells=int(r.n_cells), other_RASGEF1C=r.RASGEF1C,
                           ratio=(mgv + PSEUDO) / (r.RASGEF1C + PSEUDO)))
    wd = pd.DataFrame(wd)
    if wd.empty:
        print("WARNING: no dataset holds both microglia and peripheral monocytes or macrophages")
    else:
        wd = wd.sort_values(["dataset_id", "suspension", "other_tissue", "other_cell_type"])
    wd.to_csv(RES / "census_within_dataset.tsv", sep="\t", index=False, float_format="%.6g")
    print(wd.round(2).to_string() if len(wd) else "", flush=True)


if __name__ == "__main__":
    main()
