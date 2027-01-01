"""CELLxGENE Census: pseudo-bulks of endothelial cells and erythroid precursors, pooled per donor.

A pseudo-bulk is one dataset x donor x tissue_general x suspension type (cell or nucleus) x life stage, built from the
groups pulled by 05_census_pull.py, and is kept if it holds >= 20 cells. For the endothelial strata, the pseudo-bulks
of one donor and tissue (one donor in several datasets, such as the brain regions of one atlas) are pooled into one
unit (summed counts over summed totals, per gene over the pseudo-bulks that measured it), so each donor counts once
in every median. Allen Institute (H18.30.002) and BrainSpan (HSB...) donor IDs are matched across collections; other
donor IDs are matched within a collection only (common.donor_key). Only cells whose Census tissue_type is
"tissue" are used (organoids and cell cultures are dropped). Life stage is parsed from development_stage: adult means
an age of 18 years or more (or an adult stage term); unknown stages are dropped. Expression is CP10K: summed counts
divided by the summed per-cell totals over all genes (raw_sum), times 10,000. Genes not measured in a dataset are
missing, not zero.

Tissue classes: "brain" (Census tissue_general brain); other central nervous system classes (spinal cord, central
nervous system, and eye, which includes retina) are kept apart and are not used as comparators; every other
tissue_general is a peripheral comparator.

Writes per stratum (adult nuclei, adult cells) a per-gene table with the brain median over donors, the brain fraction
of expressing cells, the per-tissue medians and the highest peripheral tissue median (tissues with >= 3 donors), plus
per-pseudo-bulk and per-donor values for ZIP10, TfR1 and the positive controls, and erythroid-precursor medians.
"""
import re

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import OWN, INTER, RES, SHUTTLES, ZIP10, hgnc, ens_map, donor_units, pool, write_tsv, write_json

C = OWN / "census"
MIN_CELLS = 20
MIN_PB_TISSUE = 3
CNS_OTHER = {"spinal cord", "central nervous system", "eye"}
ERY = {"erythroblast", "erythroid progenitor cell", "erythroid lineage cell", "reticulocyte", "basophilic erythroblast",
       "polychromatophilic erythroblast", "orthochromatic erythroblast", "proerythroblast",
       "erythroid progenitor cell, mammalian", "enucleated reticulocyte"}
DECADE = {"third": 20, "fourth": 30, "fifth": 40, "sixth": 50, "seventh": 60, "eighth": 70, "ninth": 80}
ADULT_TERMS = ("human adult stage", "adult stage", "human aged stage", "human middle aged stage",
               "human late adulthood stage", "young adult stage", "mature stage", "late adult stage",
               "human early adulthood stage")


def life_stage(s):
    s = str(s)
    m = re.search(r"(\d+)-year-old", s)
    if m:
        return "adult" if int(m.group(1)) >= 18 else "nonadult"
    m = re.search(r"(\d+)(?:-\d+)? year-old", s)   # "60-79 year-old stage", "80 year-old and over stage"
    if m:
        return "adult" if int(m.group(1)) >= 18 else "nonadult"
    m = re.search(r"(\w+) decade", s)
    if m and m.group(1) in DECADE:
        return "adult"
    if any(t in s for t in ADULT_TERMS):
        return "adult"
    if s == "unknown" or s == "nan":
        return "unknown"
    return "nonadult"


def main():
    groups = pd.read_csv(C / "groups.tsv", sep="\t", dtype={"donor_id": str})
    sums = sp.load_npz(C / "sums.npz").tocsr()
    nexpr = sp.load_npz(C / "nexpr.npz").tocsr()
    genes = pd.read_csv(C / "genes.tsv", sep="\t")
    pres = sp.load_npz(C / "presence.npz").tocsr()
    pres_ds = pd.read_csv(C / "presence_datasets.tsv", sep="\t")["dataset_id"].tolist()
    datasets = pd.read_csv(C / "datasets.tsv", sep="\t")

    em = ens_map(hgnc())
    sym = genes["feature_id"].map(em)
    keep = sym.notna().to_numpy()
    # Collapse to HGNC symbols (a few Ensembl IDs share one symbol; sum them).
    usym = np.array(sorted(set(sym[keep])))
    A = sp.csr_matrix((np.ones(keep.sum()), (np.flatnonzero(keep), np.searchsorted(usym, sym[keep]))),
                      shape=(len(genes), len(usym)))
    sums = sums @ A
    nexpr = nexpr @ A
    presg = (pres @ A) > 0

    g = groups.copy()
    g["stage"] = g["development_stage"].map(life_stage)
    g["is_ery"] = g["cell_type"].isin(ERY)
    g = g[g["tissue_type"] == "tissue"]
    g["klass"] = np.where(g["tissue_general"] == "brain", "brain",
                          np.where(g["tissue_general"].isin(CNS_OTHER), "cns_other", "peripheral"))
    g["kind"] = np.where(g["is_ery"], "erythroid", "endothelial")
    pbkey = ["kind", "dataset_id", "donor_id", "tissue_general", "suspension_type", "stage"]
    g["pb"] = g.groupby(pbkey, sort=True).ngroup()
    pbs = g.groupby("pb").agg(**{k: (k, "first") for k in pbkey + ["klass"]}, n_cells=("n_cells", "sum"),
                              raw_sum=("raw_sum", "sum"), n_groups=("gid", "size")).reset_index()
    P = sp.csr_matrix((np.ones(len(g)), (g["pb"].to_numpy(), g["gid"].to_numpy())), shape=(len(pbs), sums.shape[0]))
    S = (P @ sums).toarray()
    N = (P @ nexpr).toarray()
    cp10k = S / pbs["raw_sum"].to_numpy()[:, None] * 1e4
    frac = N / pbs["n_cells"].to_numpy()[:, None]
    # Mask genes not measured in the pseudo-bulk's dataset.
    row = pd.Series(range(len(pres_ds)), index=pres_ds).loc[pbs["dataset_id"]].to_numpy()
    meas = presg[row, :].toarray()
    cp10k[~meas] = np.nan
    frac[~meas] = np.nan
    ok = pbs["n_cells"] >= MIN_CELLS
    pbs = pbs[ok].reset_index(drop=True)
    cp10k, frac = cp10k[ok.to_numpy()], frac[ok.to_numpy()]
    pbs = pbs.merge(datasets[["dataset_id", "collection_id", "collection_name", "dataset_title"]], on="dataset_id",
                    how="left")
    np.save(INTER / "census_pb_cp10k.npy", cp10k)
    np.save(INTER / "census_pb_frac.npy", frac)
    pd.Series(usym).to_csv(INTER / "census_genes.tsv", sep="\t", index=False, header=["symbol"])
    write_tsv(pbs, INTER / "census_pb.tsv")

    gi = {s: i for i, s in enumerate(usym)}
    n = {}
    for susp, stage in (("nucleus", "adult"), ("cell", "adult")):
        tag = f"{stage}_{susp}"
        sel = (pbs["kind"] == "endothelial") & (pbs["suspension_type"] == susp) & (pbs["stage"] == stage)
        sub = pbs[sel].reset_index(drop=True)
        Xp = cp10k[sel.to_numpy()]
        Fp = frac[sel.to_numpy()]
        # Each donor counts once per tissue: pseudo-bulks of one donor and tissue (several datasets of one atlas, for
        # example) are pooled into one unit before any median is taken.
        units, P = donor_units(sub)
        X = pool(P, Xp, sub["raw_sum"].to_numpy(float))
        F = pool(P, Fp, sub["n_cells"].to_numpy(float))
        brain = (units["klass"] == "brain").to_numpy()
        out = pd.DataFrame({"symbol": usym})
        out["brain_median"] = np.nanmedian(X[brain], axis=0)
        out["brain_mean"] = np.nanmean(X[brain], axis=0)
        out["brain_frac_median"] = np.nanmedian(F[brain], axis=0)
        tis = units.loc[units["klass"] == "peripheral", "tissue_general"].value_counts()
        tis = tis[tis >= MIN_PB_TISSUE].index.sort_values()
        med = {}
        for t in tis:
            m = (units["tissue_general"] == t).to_numpy()
            med[t] = np.nanmedian(X[m], axis=0)
        M = pd.DataFrame(med)
        out["peri_max"] = M.max(axis=1).to_numpy()
        # Genes measured in no peripheral data set have no highest tissue.
        out["peri_argmax"] = M.fillna(-np.inf).idxmax(axis=1).where(~M.isna().all(axis=1)).to_numpy()
        out["peri_p90"] = M.quantile(0.9, axis=1).to_numpy()
        cns = (units["klass"] == "cns_other").to_numpy()
        out["cns_other_median"] = np.nanmedian(X[cns], axis=0) if cns.sum() >= MIN_PB_TISSUE else np.nan
        write_tsv(out, RES / f"census_{tag}_genes.tsv", sort="symbol")
        tm = M.copy()
        tm.insert(0, "symbol", usym)
        tm = tm[tm["symbol"].isin([ZIP10] + SHUTTLES)]
        write_tsv(tm, RES / f"census_{tag}_tissue_medians_selected.tsv", sort="symbol")
        # Per-pseudo-bulk and per-donor values for ZIP10, TfR1 and the controls (brain and peripheral).
        cols = [ZIP10] + SHUTTLES
        per = sub[["pb", "dataset_id", "collection_name", "donor_id", "tissue_general", "klass", "n_cells"]].copy()
        for c in cols:
            per[c] = Xp[:, gi[c]]
        per[ZIP10 + "_frac"] = Fp[:, gi[ZIP10]]
        per["TFRC_frac"] = Fp[:, gi["TFRC"]]
        write_tsv(per, RES / f"census_{tag}_pseudobulks.tsv", sort="pb")
        don = units.copy()
        for c in cols:
            don[c] = X[:, gi[c]]
        don[ZIP10 + "_frac"] = F[:, gi[ZIP10]]
        don["TFRC_frac"] = F[:, gi["TFRC"]]
        write_tsv(don, RES / f"census_{tag}_donors.tsv", sort=["klass", "tissue_general", "donor"])
        bp = per[per["klass"] == "brain"]
        b = don[don["klass"] == "brain"]
        n[tag] = {"n_brain_pb": int(len(bp)), "n_brain_donors": int(len(b)),
                  "n_brain_donors_multi_pb": int((b["n_pb"] > 1).sum()),
                  "n_brain_pb_in_multi_pb_donors": int(b.loc[b["n_pb"] > 1, "n_pb"].sum()),
                  "n_brain_datasets": int(bp["dataset_id"].nunique()),
                  "n_brain_collections": int(bp["collection_name"].nunique()),
                  "n_peri_pb": int((sub["klass"] == "peripheral").sum()),
                  "n_peri_donor_tissues": int((units["klass"] == "peripheral").sum()),
                  "n_peri_tissues_used": len(tis), "n_cns_other_donor_tissues": int(cns.sum()),
                  "zip10_gt_tfrc": int((b[ZIP10] > b["TFRC"]).sum()),
                  "zip10_over_tfrc_median_ratio": float(np.nanmedian(b[ZIP10] / b["TFRC"])),
                  "largest_collection": bp["collection_name"].value_counts().index[0],
                  "largest_collection_n_pb": int(bp["collection_name"].value_counts().iloc[0])}

    # Erythroid precursors of adult bone marrow and blood (any suspension type), as a sink comparison.
    e = (pbs["kind"] == "erythroid") & (pbs["stage"] == "adult") & pbs["tissue_general"].isin(["bone marrow", "blood"])
    E = cp10k[e.to_numpy()]
    ery = pbs[e][["pb", "dataset_id", "donor_id", "tissue_general", "suspension_type", "n_cells"]].copy()
    for c in [ZIP10] + SHUTTLES:
        ery[c] = E[:, gi[c]]
    write_tsv(ery, RES / "census_erythroid_pseudobulks.tsv", sort="pb")
    eg = pd.DataFrame({"symbol": usym, "ery_median": np.nanmedian(E, axis=0)})
    write_tsv(eg, RES / "census_erythroid_genes.tsv", sort="symbol")
    n["erythroid"] = {"n_pb": int(e.sum()), "n_datasets": int(ery["dataset_id"].nunique()),
                      "tissues": sorted(ery["tissue_general"].unique().tolist())}
    n["n_groups_total"] = int(len(groups))
    n["n_groups_non_tissue"] = int((groups["tissue_type"] != "tissue").sum())
    n["n_cells_summed"] = int(groups["n_cells"].sum())
    write_json(n, RES / "n06_census.json")
    print(n)


if __name__ == "__main__":
    main()
