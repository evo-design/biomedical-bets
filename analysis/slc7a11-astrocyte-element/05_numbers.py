#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json.

Reads only results/ (populations.tsv, windows.tsv, family_totals.tsv, locus.tsv, scan_*.tsv). Values are rounded
here to the precision shown on the page or slightly finer.
"""
import json

import numpy as np
import pandas as pd

import groups as G

R = G.RESULTS
PROMOTERS = ["SLC7A11", "GFAP", "AQP4", "ALDH1L1", "SLC1A2", "ALB", "APOA1", "GAPDH", "ACTB"]


def r(x, d=3):
    return float(round(float(x), d))


def main():
    win = pd.read_csv(R / "windows.tsv", sep="\t")
    p = pd.read_csv(R / "populations.tsv", sep="\t")
    ft = pd.read_csv(R / "family_totals.tsv", sep="\t")
    loc = pd.read_csv(R / "locus.tsv", sep="\t")
    grid = pd.read_csv(R / "scan_grid.tsv", sep="\t")
    cand = pd.read_csv(R / "scan_candidates.tsv", sep="\t")
    hist = pd.read_csv(R / "scan_hist.tsv", sep="\t")
    ins = p["insertions"].clip(lower=1)
    wnames = list(win["name"])
    C = {n: p[n] / ins * 1e6 for n in wnames}
    e = C["element"]
    g = p["group"]
    deep = p["deep"].astype(bool)
    liver = p["liver"].astype(bool)
    ha = g.isin(["astro_healthy_big", "astro_healthy_other"])
    P = g == "periph"
    PD = P & deep
    BO = (g == "brain_other_healthy") & deep
    out = {}

    # the element
    w = win.set_index("name").loc["element"]
    out["element"] = {"source_id": w["source_id"], "class": w["region_class"],
                      "kb_upstream_of_slc7a11_tss": r(w["centre_upstream_of_tss"] / 1000, 1),
                      "kb_upstream_of_slc7a11_tss_round": int(round(w["centre_upstream_of_tss"] / 1000)),
                      "bp_upstream_of_slc7a11_tss": int(w["centre_upstream_of_tss"])}

    # astrocytes
    per = (p[ha].assign(cpm=e[ha]).groupby("family")["cpm"].agg(["size", "median"]).reset_index()
           .sort_values("median"))
    out["astro"] = {
        "n_healthy": int(ha.sum()), "n_big": int((g == "astro_healthy_big").sum()),
        "n_other": int((g == "astro_healthy_other").sum()), "n_healthy_studies": int(per.shape[0]),
        "n_other_studies": int(per.shape[0] - 1),
        "median_healthy": r(e[ha].median()), "median_big": r(e[g == "astro_healthy_big"].median()),
        "median_other": r(e[g == "astro_healthy_other"].median()),
        "median_big_1dp": r(e[g == "astro_healthy_big"].median(), 1),
        "median_other_1dp": r(e[g == "astro_healthy_other"].median(), 1),
        "per_study_min": r(per["median"].min(), 1), "per_study_max": r(per["median"].max(), 1),
        "per_study": {f: {"n": int(n), "median": r(m)} for f, n, m in per[["family", "size", "median"]].itertuples(index=False)},
        "frac_healthy_on": r((e[ha] >= G.ON).mean(), 4),
        "frac_other_on": r((e[g == "astro_healthy_other"] >= G.ON).mean(), 4),
        # donors behind the populations (the largest study profiled many regions of few adults)
        "n_donors_big": int(p.loc[g == "astro_healthy_big", "donor_key"].nunique()),
        "n_donors_other": int(p.loc[g == "astro_healthy_other", "donor_key"].nunique()),
    }
    for k in ["astro_disease", "astro_glioma", "astro_developmental"]:
        s = p[g == k]
        out["astro"][k] = {"n": int(len(s)), "n_families": int(s["family"].nunique()), "median": r(e[g == k].median()),
                           "median_2dp": r(e[g == k].median(), 2)}
    out["astro"]["auroc_disease_vs_healthy"] = r(G.auroc(e[g == "astro_disease"], e[ha]), 2)
    out["astro"]["auroc_disease_vs_healthy_other"] = r(G.auroc(e[g == "astro_disease"], e[g == "astro_healthy_other"]), 2)

    # periphery
    worst = p[PD].assign(cpm=e[PD]).sort_values(["cpm", "column"], ascending=[False, True]).iloc[0]
    shallow = p[P].assign(cpm=e[P]).sort_values(["cpm", "column"], ascending=[False, True]).iloc[0]
    floored = np.where(p["element"] >= 3, e, 0.0)
    tc = p[PD].assign(cpm=e[PD]).groupby(["tissue", "cell_type"])["cpm"].agg(["size", "median"])
    tc3 = tc[tc["size"] >= 3]
    out["periph"] = {
        "n": int(P.sum()), "n_deep": int(PD.sum()), "n_families": int(p.loc[P, "family"].nunique()),
        "n_tissues": int(p.loc[P, "tissue"].nunique()), "n_donors": int(p.loc[P, "donor_key"].nunique()),
        "deep_max": r(e[PD].max()), "deep_max_population": f"{worst['family']}|{worst['tissue']}|{worst['cell_type']}",
        "deep_max_raw": int(worst["element"]), "deep_n_on": int((e[PD] >= G.ON).sum()),
        "deep_n_ge1": int((e[PD] >= 1).sum()),
        "deep_p995": r(np.percentile(e[PD], 99.5), 2), "floored_p995": r(np.percentile(floored[P.values], 99.5), 2),
        "deep_median": r(e[PD].median()),
        "shallow_max": r(shallow["cpm"], 1), "shallow_max_raw": int(shallow["element"]),
        "shallow_max_insertions": int(shallow["insertions"]),
        "shallow_max_population": f"{shallow['family']}|{shallow['tissue']}|{shallow['cell_type']}",
        "auroc_all_depth": r(G.auroc(e[ha], e[P]), 4), "auroc_deep": r(G.auroc(e[ha & deep], e[PD]), 4),
        "auroc_deep_without_big": r(G.auroc(e[(g == "astro_healthy_other") & deep], e[PD]), 4),
        "n_tissue_celltype_groups_ge3_deep": int(len(tc3)), "max_group_median": r(tc3["median"].max(), 2),
        "n_groups_median_on": int((tc3["median"] >= G.ON).sum()),
    }
    hep = liver & p["cell_type"].str.contains("Hepatocyte")
    out["liver"] = {
        "n": int(liver.sum()), "n_deep": int((liver & deep).sum()), "n_donors": int(p.loc[liver, "donor_key"].nunique()),
        "max_any": r(e[liver].max()), "max_deep": r(e[liver & deep].max()),
        "max_floored": r(floored[liver.values].max()),
        "pooled": r(p.loc[liver, "element"].sum() / p.loc[liver, "insertions"].sum() * 1e6),
        "n_hepatocyte": int(hep.sum()), "hepatocyte_max": r(e[hep].max(), 2),
        "hepatocyte_alb_min": r(C["promoter_ALB"][hep].min(), 1), "hepatocyte_alb_max": r(C["promoter_ALB"][hep].max(), 1),
        "hepatocyte_apoa1_min": r(C["promoter_APOA1"][hep].min(), 1),
        "hepatocyte_apoa1_max": r(C["promoter_APOA1"][hep].max(), 1),
        "hepatocyte_aldh1l1_min": r(C["promoter_ALDH1L1"][hep].min(), 1),
        "hepatocyte_aldh1l1_max": r(C["promoter_ALDH1L1"][hep].max(), 1),
    }
    anyliver = p["tissue"].str.contains("liver|hepat", case=False) & deep
    out["liver"]["all_contexts_n_deep"] = int(anyliver.sum())
    out["liver"]["all_contexts_n_donors"] = int(p.loc[anyliver, "donor_key"].nunique())
    out["liver"]["all_contexts_max"] = r(e[anyliver].max(), 2)
    out["liver"]["all_contexts_by_group"] = {k: int(v) for k, v in p.loc[anyliver, "group"].value_counts().sort_index().items()}
    out["liver"]["n_hepatocyte_donors"] = int(p.loc[hep, "donor_key"].nunique())
    out["liver"]["disease_fibrosis_steatosis_n_deep"] = int((anyliver & (g == "periph_disease")).sum())
    out["liver"]["disease_max"] = r(e[anyliver & (g == "periph_disease")].max(), 2)
    out["liver"]["tumor_adjacent_max"] = r(e[anyliver & (g == "periph_tumor_nonmalignant")].max(), 2)
    out["liver"]["malignant_max"] = r(e[anyliver & (g == "malignant_nonbrain")].max(), 2)
    nerve = p["nerve"].astype(bool) & p["cell_type"].str.contains("Schwann")
    out["nerve"] = {"n_schwann": int(nerve.sum()), "schwann_max": r(e[nerve].max(), 2),
                    "n_nerve": int(p["nerve"].sum()), "nerve_max": r(e[p["nerve"].astype(bool)].max(), 2)}

    # other brain cells
    bo = p[BO].assign(cpm=e[BO]).sort_values(["cpm", "column"], ascending=[False, True])
    micro = bo[bo["cell_type"].str.contains("icroglia")]
    opc = bo[bo["cell_type"].str.contains("OPC|precursor", case=False)]
    out["brain_other"] = {"n_deep": int(BO.sum()), "p95": r(np.percentile(e[BO], 95), 2),
                          "max": r(bo["cpm"].iloc[0], 2), "max_cell_type": bo["cell_type"].iloc[0],
                          "opc_max": r(opc["cpm"].max(), 2), "microglia_max": r(micro["cpm"].max(), 2),
                          "auroc_deep": r(G.auroc(e[ha & deep], e[BO]), 4),
                          "auroc_deep_without_big": r(G.auroc(e[(g == "astro_healthy_other") & deep],
                                                              e[BO & (p["family"] != "GSE244618")]), 4),
                          "frac_on": r((e[BO] >= G.ON).mean(), 4), "n_on": int((e[BO] >= G.ON).sum())}

    # stressed and diseased states outside the brain; the SLC7A11 promoter for comparison
    sp = C["promoter_SLC7A11"]
    out["states"] = {}
    for k in ["periph", "periph_disease", "periph_tumor_nonmalignant", "malignant_nonbrain"]:
        m = (g == k) & deep
        out["states"][k] = {"n_deep": int(m.sum()), "n_families": int(p.loc[m, "family"].nunique()),
                            "element_max": r(e[m].max(), 2), "element_n_on": int((e[m] >= G.ON).sum()),
                            "element_frac_on": r((e[m] >= G.ON).mean(), 4),
                            "promoter_frac_on": r((sp[m] >= G.ON).mean(), 3),
                            "promoter_median": r(sp[m].median(), 2)}
    out["states"]["astro_healthy"] = {"n": int(ha.sum()), "element_frac_on": r((e[ha] >= G.ON).mean(), 3),
                                      "promoter_frac_on": r((sp[ha] >= G.ON).mean(), 3)}
    outside = g.isin(["periph", "periph_disease", "periph_tumor_nonmalignant", "malignant_nonbrain"]) & deep
    out["states"]["all_outside_brain"] = {"n_deep": int(outside.sum()), "element_max": r(e[outside].max(), 2),
                                          "element_n_on": int((e[outside] >= G.ON).sum())}
    # range of SLC7A11 promoter open percentages over the four groups outside the brain, in whole percent
    pp = [100 * (sp[(g == k) & deep] >= G.ON).mean() for k in ["periph", "periph_disease", "periph_tumor_nonmalignant",
                                                              "malignant_nonbrain"]]
    out["states"]["promoter_pct_outside_min_int"] = int(np.floor(min(pp) + 0.5))
    out["states"]["promoter_pct_outside_max_int"] = int(np.floor(max(pp) + 0.5))
    out["states"]["nonhealthy_outside_brain_n_deep"] = int((outside & ~P).sum())
    out["states"]["nonhealthy_outside_brain_n_all"] = int(g.isin(["periph_disease", "periph_tumor_nonmalignant",
                                                                  "malignant_nonbrain"]).sum())

    # group sizes drawn in Figure 1B (deep populations only)
    figgroups = {"astro_healthy_big": g == "astro_healthy_big", "astro_healthy_other": g == "astro_healthy_other",
                 "astro_disease": g == "astro_disease", "astro_glioma": g == "astro_glioma",
                 "brain_other_healthy": g == "brain_other_healthy", "liver": P & liver, "periph_other": P & ~liver,
                 "periph_disease": g == "periph_disease", "periph_tumor_nonmalignant": g == "periph_tumor_nonmalignant",
                 "malignant_nonbrain": g == "malignant_nonbrain"}
    out["fig1b_n_deep"] = {k: int((m & deep).sum()) for k, m in figgroups.items()}

    # promoter controls
    ctl = {}
    for gname in PROMOTERS:
        c = C[f"promoter_{gname}"]
        ctl[gname] = {"astro_median": r(c[ha].median(), 2), "periph_deep_frac_on": r((c[PD] >= G.ON).mean(), 4),
                      "periph_deep_n_on": int((c[PD] >= G.ON).sum()), "liver_deep_max": r(c[liver & deep].max(), 2),
                      "brain_other_frac_on": r((c[BO] >= G.ON).mean(), 4)}
    ctl["element"] = {"astro_median": r(e[ha].median(), 2), "periph_deep_frac_on": r((e[PD] >= G.ON).mean(), 4),
                      "periph_deep_n_on": int((e[PD] >= G.ON).sum()), "liver_deep_max": r(e[liver & deep].max(), 2),
                      "brain_other_frac_on": r((e[BO] >= G.ON).mean(), 4)}
    out["controls"] = ctl
    out["controls_pct"] = {k: r(100 * v["periph_deep_frac_on"], 1) for k, v in ctl.items()}

    # study-wide zero check (every population of each study)
    big = ft[ft["family"] == G.BIG_STUDY].iloc[0]
    zero_el = ft[(ft["element_raw"] == 0) & (ft["periph"] > 0)]
    zf = ft[ft["family"].isin(zero_el["family"])]
    out["study_zero_fat3_raw_in_zero_families"] = int(zf["fat3_raw"].sum())
    out["study_zero"] = {
        "big_populations": int(big["populations"]), "big_insertions_billion": r(big["insertions"] / 1e9, 1),
        "big_fat3_raw": int(big["fat3_raw"]), "big_element_raw": int(big["element_raw"]),
        "periph_families": int((ft["periph"] > 0).sum()),
        "periph_families_zero_at_element": int(len(zero_el)),
        "periph_families_with_element_insertions": int((ft["periph"] > 0).sum() - len(zero_el)),
        "periph_families_zero_at_element_list": sorted(zero_el["family"].tolist()),
        "zero_family_deep_periph": int(zero_el["periph_deep"].sum()),
        "zero_family_max_insertions_billion": r(zero_el["insertions"].max() / 1e9, 2) if len(zero_el) else 0.0,
        # insertions at the nearest candidate elements on either side of the element in those studies
        "zero_family_left_raw": int(zero_el["element_left_raw"].sum()),
        "zero_family_right_raw": int(zero_el["element_right_raw"].sum()),
        "zero_family_tissues": sorted(set(p.loc[p["family"].isin(zero_el["family"]), "tissue"])),
        "families_zero_ge_1e9": sorted(ft[((ft["element_raw"] == 0) | (ft["fat3_raw"] == 0))
                                          & (ft["insertions"] >= 1e9)]["family"].tolist()),
    }
    # FAT3-locus window (example of a study-wide coverage gap)
    f = C["fat3_element"]
    out["fat3"] = {"median_healthy_big": r(f[g == "astro_healthy_big"].median(), 2),
                   "median_healthy_other": r(f[g == "astro_healthy_other"].median(), 2),
                   "median_disease": r(f[g == "astro_disease"].median(), 2),
                   "auroc_disease_vs_healthy_all": r(G.auroc(f[g == "astro_disease"], f[ha]), 2),
                   "auroc_disease_vs_healthy_other": r(G.auroc(f[g == "astro_disease"], f[g == "astro_healthy_other"]), 2)}

    # locus
    lopen = (loc[["astro_big_median", "astro_other_median"]].min(axis=1) >= G.ON)
    out["locus"] = {"n_windows": int(len(loc)), "flank_kb": int(G.LOCUS_FLANK / 1000), "n_astro_open": int(lopen.sum()),
                    "n_astro_open_periph_closed": int((lopen & (loc["periph_deep_max"] < G.ON)).sum())}

    # genome-wide scan
    def gsel(a, pmax, b):
        s = grid[(grid["astro_min_at_least"] == a) & (grid["periph_deep_max_below"] == pmax)
                 & (grid["brain_other_p95_below"].astype(str) == b)]
        return s.iloc[0]
    g2 = gsel(2.0, 2.0, "none")
    g5 = gsel(5.0, 2.0, "none")
    g2b = gsel(2.0, 2.0, "2.0")
    g5b = gsel(5.0, 2.0, "2.0")
    me = cand[cand["region_id"] == G.ELEMENT]
    strong = cand[cand["astro_min"] >= 5]
    out["scan"] = {
        "n_elements": int(g2["n_elements"]), "n_elements_million": r(g2["n_elements"] / 1e6, 2),
        "n_astro_open": int(g2["n_astro_open"]),
        "n_open_closed": int(g2["n_selected"]), "frac_open_closed": r(g2["n_selected"] / g2["n_astro_open"], 4),
        "pct_open_closed": r(100 * g2["n_selected"] / g2["n_astro_open"], 1),
        "n_open_closed_brain": int(g2b["n_selected"]),
        "n_astro_open5": int(g5["n_astro_open"]), "n_open5_closed": int(g5["n_selected"]),
        "n_open5_closed_brain": int(g5b["n_selected"]), "n_hist": int(hist["n"].sum()),
        "strong_nearest_genes": sorted(set(strong["nearest_gene"])),
        "strong_element_rank_periph_p995": int((strong["periph_p995"] < float(me["periph_p995"].iloc[0])).sum() + 1),
        "element_rank": int(me["rank_by_astro_min"].iloc[0]) if len(me) else -1,
        "top": [{k: (v if isinstance(v, str) else r(v, 2)) for k, v in row.items()}
                for row in cand.head(10)[["region_id", "nearest_gene", "astro_min", "periph_max", "liver_max",
                                          "brain_p95"]].to_dict("records")],
        "n_candidates_brain_p95_lt2": int((cand["brain_p95"] < G.ON).sum()),
    }
    # rank among candidates that are also closed in other brain cells
    cb = cand[cand["brain_p95"] < G.ON].reset_index(drop=True)
    out["scan"]["element_rank_brain"] = int(cb.index[cb["region_id"] == G.ELEMENT][0] + 1) if (cb["region_id"] == G.ELEMENT).any() else -1

    (G.HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
