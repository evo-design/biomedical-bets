"""Step 9. In situ protein: how much of the CD8α signal in a human spleen section sits on
cells that are not T cells, compared with lymph node, tonsil and thymus imaged on the same slides?

Data: MIBI-TOF images of a tissue microarray of archival human tissue, six serial sections, each stained with a
16-antibody panel that includes CD8 (clone C8/144B, which recognises CD8α), CD3, CD31, CD45, CD20 and CD56; per-cell
mean intensities from Mesmer segmentation (Liu et al. 2022, Zenodo 5945388). One spleen core (R2C12), three lymph
node, four tonsil and two thymus cores. Each core appears once per section, so the spleen has six technical replicates
from one donor.

Primary rules: per field of view (one core in one section), a cell is
CD8-positive (or CD3-, CD31-positive) when its mean intensity exceeds the 95th percentile of that marker in the B cells
of the same field (the authors' B_cell phenotype; fields with fewer than 50 B cells use all B, macrophage, dendritic,
fibroblast and epithelial cells). Sensitivity at the 90th and 99th percentiles. CD8 signal of a cell = (mean CD8
minus the reference median) x area, summed over CD8-positive cells.

Exploratory additions: CD45-low (below the 5th percentile of the
reference B cells, or of the B cells, macrophages, and dendritic cells in fields with fewer than 50 B cells) to separate
non-leukocytes, and a T-cell bleed test: if the CD8 on CD3-negative cells came from
adjacent T cells, CD3 should come with it at the T-cell CD3:CD8 ratio of the same field.

Outputs (results/): mibi_fovs.tsv, mibi_numbers.json
"""
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

from common import DL, RES, write_json, write_tsv

ZIP = DL / "mibi/DataTables.zip"
TISSUES = ["Spleen", "Lymph node", "Tonsil", "Thymus"]
QUANTS = [0.90, 0.95, 0.99]
MAIN_Q = 0.95
MIN_REF = 50
PHENOTYPES = ["T_cell", "Macrophage", "Fibroblast", "DC", "Endothelial", "NK_cell", "B_cell", "Epithelial"]
SEED = 20261224


def fov_stats(d, q):
    ref = d[d["phenotype"] == "B_cell"]
    if len(ref) < MIN_REF:
        ref = d[d["phenotype"].isin(["B_cell", "Macrophage", "DC", "Fibroblast", "Epithelial"])]
    bg8, bg3 = ref["CD8"].median(), ref["CD3"].median()
    p8 = d["CD8"] > ref["CD8"].quantile(q)
    p3 = d["CD3"] > ref["CD3"].quantile(q)
    p31 = d["CD31"] > ref["CD31"].quantile(q)
    # CD45-low is judged against leukocytes only: the broader fallback reference holds CD45-negative fibroblasts and
    # epithelial cells, whose CD45 would pull the 5th percentile to near zero
    ref45 = ref[ref["phenotype"].isin(["B_cell", "Macrophage", "DC"])]
    low45 = d["CD45"] < ref45["CD45"].quantile(0.05)
    x8 = (d["CD8"] - bg8).clip(lower=0)
    x3 = (d["CD3"] - bg3).clip(lower=0)
    sig = x8 * d["area"]
    tot = sig[p8].sum()
    t, n = p8 & p3, p8 & ~p3
    # T-cell bleed test: CD3 expected on CD3-negative CD8+ cells if their CD8 were T-cell signal.
    t_ratio = x3[t].sum() / x8[t].sum()
    exp3 = t_ratio * x8[n].mean()
    return {
        "n_cells": len(d), "n_ref": len(ref), "n_ref_cd45": len(ref45), "n_cd8pos": int(p8.sum()), "n_cd3neg_cd8pos": int(n.sum()),
        "frac_cd8pos_cd3neg": float(n.sum() / p8.sum()),
        "share_cd3neg": float(sig[n].sum() / tot),
        "share_cd3neg_cd45low": float(sig[n & low45].sum() / tot),
        "share_cd3neg_cd31pos": float(sig[n & p31].sum() / tot),
        "cd31pos_frac_cd3neg_cd8pos": float((n & p31).sum() / max(n.sum(), 1)),
        "cd31pos_frac_cd3pos_cd8pos": float((t & p31).sum() / max(t.sum(), 1)),
        "cd45low_frac_cd3neg_cd8pos": float((n & low45).sum() / max(n.sum(), 1)),
        "cd45low_frac_cd3pos_cd8pos": float((t & low45).sum() / max(t.sum(), 1)),
        "cd8_per_cell_ratio": float((x8[n] * d.loc[n, "area"]).median() / (x8[t] * d.loc[t, "area"]).median()),
        "cd3_bleed_obs_over_exp": float(x3[n].mean() / exp3) if exp3 > 0 else np.nan,
        "cd45_median_cd3neg_cd8pos": float(d.loc[n, "CD45"].median()),
        "cd45_median_cd3pos_cd8pos": float(d.loc[t, "CD45"].median()),
        # The data set's own phenotype calls for CD3-negative, CD45-low CD8+ cells (the calls were
        # made by the data's authors and probably use CD8 itself).
        **{f"pheno_{ph}_frac_cd3neg_cd45low": float((d.loc[n & low45, "phenotype"] == ph).mean())
           if (n & low45).sum() else np.nan for ph in PHENOTYPES},
    }


def main():
    with zipfile.ZipFile(ZIP) as z:
        cells = pd.read_csv(z.open("cell_table_size_normalized_clusters.csv"))
        tissue = pd.read_csv(z.open("tissue_data.csv"))
    cells["core"] = cells["fov"].str.split("_").str[-1]
    cells = cells.merge(tissue, left_on="core", right_on="Core", how="left")
    # Eight cores of the cell table are not in the paper's 21-core tissue map (tissue_data.csv); they are left out.
    unlabelled = cells["Tissue"].isna()
    print(f"WARNING: {int(unlabelled.sum())} cells in {cells.loc[unlabelled, 'core'].nunique()} cores without a "
          f"tissue label are left out: {sorted(cells.loc[unlabelled, 'core'].unique())}")
    n_unlabelled = int(unlabelled.sum())
    cells = cells[cells["Tissue"].isin(TISSUES)]
    rows = []
    for q in QUANTS:
        for fov, d in cells.groupby("fov", sort=True):
            r = fov_stats(d, q)
            r.update({"quantile": q, "fov": fov, "tissue": d["Tissue"].iloc[0], "core": d["core"].iloc[0]})
            rows.append(r)
    tab = pd.DataFrame(rows)
    tab = tab[["quantile", "tissue", "core", "fov"] + [c for c in tab.columns
                                                       if c not in ("quantile", "tissue", "core", "fov")]]
    tab = tab.sort_values(["quantile", "tissue", "core", "fov"]).reset_index(drop=True)
    write_tsv(tab, RES / "mibi_fovs.tsv")

    out = {"n_cells_lymphoid": int(cells.shape[0]), "seed": SEED, "n_cells_unlabelled_cores": n_unlabelled}
    m = tab[tab["quantile"] == MAIN_Q]
    for t in TISSUES:
        d = m[m["tissue"] == t]
        k = t.lower().replace(" ", "_")
        out[f"{k}_n_fovs"] = int(len(d))
        out[f"{k}_n_cores"] = int(d["core"].nunique())
        for col in ["share_cd3neg", "share_cd3neg_cd45low", "share_cd3neg_cd31pos", "cd8_per_cell_ratio",
                    "cd3_bleed_obs_over_exp", "cd45low_frac_cd3neg_cd8pos", "cd45low_frac_cd3pos_cd8pos",
                    "cd31pos_frac_cd3neg_cd8pos", "cd31pos_frac_cd3pos_cd8pos", "frac_cd8pos_cd3neg"]:
            out[f"{k}_{col}_median"] = float(d[col].median())
        for ph in PHENOTYPES:
            out[f"{k}_pheno_{ph}_frac_cd3neg_cd45low_median"] = float(d[f"pheno_{ph}_frac_cd3neg_cd45low"].median())
        out[f"{k}_share_cd3neg_min"] = float(d["share_cd3neg"].min())
        out[f"{k}_share_cd3neg_max"] = float(d["share_cd3neg"].max())
        out[f"{k}_share_cd3neg_cd45low_min"] = float(d["share_cd3neg_cd45low"].min())
        out[f"{k}_share_cd3neg_cd45low_max"] = float(d["share_cd3neg_cd45low"].max())
    out["n_cells_spleen"] = int((cells["Tissue"] == "Spleen").sum())
    # Spleen against the pooled lymphoid controls: section-level difference in medians with a bootstrap that resamples
    # spleen sections and control cores (control fields averaged within core first).
    rng = np.random.default_rng(SEED)
    sp = m[m["tissue"] == "Spleen"]
    ctl = m[m["tissue"] != "Spleen"].groupby("core")[["share_cd3neg", "share_cd3neg_cd45low"]].median()
    ln = m[m["tissue"] == "Lymph node"].groupby("core")[["share_cd3neg", "share_cd3neg_cd45low"]].median()
    for col in ["share_cd3neg", "share_cd3neg_cd45low"]:
        diffs, diffs_ln = [], []
        for _ in range(5000):
            s = rng.choice(sp[col].to_numpy(), len(sp))
            c = rng.choice(ctl[col].to_numpy(), len(ctl))
            l = rng.choice(ln[col].to_numpy(), len(ln))
            diffs.append(np.median(s) - np.median(c))
            diffs_ln.append(np.median(s) - np.median(l))
        out[f"diff_{col}_vs_controls"] = float(sp[col].median() - ctl[col].median())
        out[f"diff_{col}_vs_controls_ci_lo"], out[f"diff_{col}_vs_controls_ci_hi"] = (
            float(x) for x in np.percentile(diffs, [2.5, 97.5]))
        out[f"diff_{col}_vs_ln"] = float(sp[col].median() - ln[col].median())
        out[f"diff_{col}_vs_ln_ci_lo"], out[f"diff_{col}_vs_ln_ci_hi"] = (
            float(x) for x in np.percentile(diffs_ln, [2.5, 97.5]))
        out[f"mw_p_{col}_spleen_vs_control_fovs"] = float(stats.mannwhitneyu(
            sp[col], m.loc[m["tissue"] != "Spleen", col], alternative="greater").pvalue)
        out[f"spleen_sections_above_all_control_cores_{col}"] = int((sp[col] > ctl[col].max()).sum())
        out[f"n_control_cores"] = int(len(ctl))
        out[f"control_core_max_{col}"] = float(ctl[col].max())
    for q in QUANTS:
        d = tab[tab["quantile"] == q]
        out[f"q{int(q * 100)}_spleen_share_cd3neg"] = float(d.loc[d["tissue"] == "Spleen", "share_cd3neg"].median())
        out[f"q{int(q * 100)}_spleen_share_cd3neg_cd45low"] = float(
            d.loc[d["tissue"] == "Spleen", "share_cd3neg_cd45low"].median())
        out[f"q{int(q * 100)}_control_share_cd3neg_cd45low"] = float(
            d[d["tissue"] != "Spleen"].groupby("core")["share_cd3neg_cd45low"].median().median())
    write_json(RES / "mibi_numbers.json", out)
    print(m.groupby("tissue")[["share_cd3neg", "share_cd3neg_cd45low", "share_cd3neg_cd31pos", "cd8_per_cell_ratio",
                               "cd3_bleed_obs_over_exp"]].median().round(3).to_string())
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
