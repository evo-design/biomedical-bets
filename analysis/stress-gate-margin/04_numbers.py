#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounded values are computed here)."""
import json

import numpy as np
import pandas as pd

from common import GENESETS, HERE, RESULTS


def r(x, d=2):
    return float(round(float(x), d))


def main():
    ps = pd.read_csv(RESULTS / "paired_summary.tsv", sep="\t").set_index("score")
    bt = pd.read_csv(RESULTS / "paired_by_type.tsv", sep="\t")
    pp = pd.read_csv(RESULTS / "paired_pairs.tsv", sep="\t")
    pg = pd.read_csv(RESULTS / "paired_pergene.tsv", sep="\t").pivot(index="project", columns="gene", values="median_log2fc")
    rs = pd.read_csv(RESULTS / "reference_summary.tsv", sep="\t")
    ref = pd.read_csv(RESULTS / "references.tsv", sep="\t")
    st = pd.read_csv(RESULTS / "states.tsv", sep="\t")
    tm = pd.read_csv(RESULTS / "tumour_medians.tsv", sep="\t")
    isch = pd.read_csv(RESULTS / "ischaemia.tsv", sep="\t")
    cp = pd.read_csv(RESULTS / "cptac.tsv", sep="\t").set_index("cohort")
    sc = pd.read_csv(RESULTS / "sample_counts.tsv", sep="\t").set_index("stage")["n"]
    out = {}

    # ---- paired tumour vs adjacent normal
    m = ps.loc["ISR10"]
    b = bt[bt["score"] == "ISR10"].set_index("project")
    out["paired"] = {
        "n_types": int(m["n_types"]), "n_pairs": int(len(pp)), "median_fold": r(m["median_fold"]),
        "min_fold": r(m["min_fold"]), "min_type": m["min_type"], "max_fold": r(m["max_fold"]), "max_type": m["max_type"],
        "n_ge2": int(m["n_ge2"]), "n_lt1": int(m["n_lt1"]), "n_gt1": int(m["n_gt1"]), "n_ge1_5": int(m["n_ge1_5"]),
        "n_up_p05": int(m["n_up_p05"]), "n_down_p05": int(m["n_down_p05"]),
        "types_ge2": sorted(b.index[b["fold"] >= 2].tolist()), "types_lt1": sorted(b.index[b["fold"] < 1].tolist()),
        "types_down_p05": sorted(b.index[(b["fold"] < 1) & (b["wilcoxon_p"] < 0.05)].tolist()),
        "fold_by_type": {P: r(v) for P, v in b["fold"].items()},
        "median_log2_by_type": {P: r(v) for P, v in b["median_d"].items()},
        "n_pairs_by_type": {P: int(v) for P, v in b["n_pairs"].items()},
        "frac_tumour_higher_by_type": {P: r(100 * v, 0) for P, v in b["frac_tumour_higher"].items()},
        "pooled_pct_tumour_higher": r(100 * np.mean(pp["d_ISR10"] > 0), 1),
        "pooled_pct_normal_ge_tumour": r(100 * np.mean(pp["d_ISR10"] <= 0), 1),
        "pooled_pct_ge2fold": r(100 * np.mean(pp["d_ISR10"] >= 1), 1),
        "pooled_median_log2": r(np.median(pp["d_ISR10"])),
        "pooled_median_fold": r(2 ** np.median(pp["d_ISR10"])),
        "max_below2_type": b.index[b["fold"] < 2][np.argmax(b.loc[b["fold"] < 2, "fold"].to_numpy())],
        "max_below2_fold": r(b.loc[b["fold"] < 2, "fold"].max()),
    }
    off = pd.read_csv(RESULTS / "offset_sensitivity.tsv", sep="\t", keep_default_na=False)
    o1 = off[off["offset"] == 1.0].iloc[0]
    assert int(o1["n_ge2"]) == out["paired"]["n_ge2"] and int(o1["n_lt1"]) == out["paired"]["n_lt1"]
    assert r(o1["median_fold"]) == out["paired"]["median_fold"]
    so = off[off["offset"] < 1.0]
    out["offset_sensitivity"] = {
        f"{row.offset:g}": {"median_fold": r(row.median_fold), "n_ge2": int(row.n_ge2), "n_lt1": int(row.n_lt1),
                            "types_lt1": row.types_lt1.split(",") if row.types_lt1 else []} for row in so.itertuples()}
    out["offset_small_median_fold_range"] = [r(so["median_fold"].min()), r(so["median_fold"].max())]
    out["offset_small_n_lt1_range"] = [int(so["n_lt1"].min()), int(so["n_lt1"].max())]
    out["offset_small_n_ge2_range"] = [int(so["n_ge2"].min()), int(so["n_ge2"].max())]
    n = ps.loc["ISR10_noATF3"]
    bn = bt[bt["score"] == "ISR10_noATF3"].set_index("project")
    out["no_atf3"] = {"n_ge2": int(n["n_ge2"]), "median_fold": r(n["median_fold"]),
                      "types_ge2": sorted(bn.index[bn["fold"] >= 2].tolist()),
                      "fold_by_type": {P: r(v) for P, v in bn["fold"].items()}}
    # illustration only: a gate whose output rises as the 4th power of its input near threshold
    out["steep_gate_hill4_output_ratio"] = r(m["median_fold"] ** 4, 1)
    p = ps.loc["PROLIF"]
    bp = bt[bt["score"] == "PROLIF"].set_index("project")
    out["prolif"] = {"n_ge2": int(p["n_ge2"]), "n_types": int(p["n_types"]), "median_fold": r(p["median_fold"]),
                     "min_fold": r(p["min_fold"]), "max_fold": r(p["max_fold"]),
                     "fold_by_type": {P: r(v) for P, v in bp["fold"].items()}}
    out["genesets"] = {}
    for k, lab in GENESETS.items():
        g = ps.loc[k]
        out["genesets"][k] = {"label": lab, "n_genes": int(g["n_genes"]), "n_ge2": int(g["n_ge2"]),
                              "median_fold": r(g["median_fold"]), "max_fold": r(g["max_fold"]), "max_type": g["max_type"]}
    out["genesets_median_fold_range"] = [min(v["median_fold"] for v in out["genesets"].values()),
                                         max(v["median_fold"] for v in out["genesets"].values())]
    out["genesets_max_fold"] = max(v["max_fold"] for v in out["genesets"].values())

    # per-gene paired changes
    out["pergene"] = {
        "n_types_up": {g: int((pg[g] > 0).sum()) for g in pg.columns},
        "n_types_down": {g: int((pg[g] < 0).sum()) for g in pg.columns},
        "n_types_down_2fold": {g: int((pg[g] <= -1).sum()) for g in pg.columns},
        "TRIB3_range": [r(pg["TRIB3"].min()), r(pg["TRIB3"].max())],
        "ATF3_median_log2_across_types": r(pg["ATF3"].median()),
    }

    # ---- unpaired references
    out["references"] = {}
    for _, row in rs[rs["score"] == "ISR10"].iterrows():
        rr = ref[(ref["score"] == "ISR10") & (ref["reference"] == row["reference"])]
        out["references"][row["reference"]] = {
            "n_types": int(row["n_types"]), "n_ge2": int(row["n_ge2"]), "n_lt1": int(row["n_lt1"]),
            "median_fold": r(row["median_fold"]), "min_fold": r(row["min_fold"]), "max_fold": r(row["max_fold"]),
            "types_ge2": sorted(rr.loc[rr["fold"] >= 2, "project"].tolist()),
            "fold_by_type": {P: r(v) for P, v in zip(rr["project"], rr["fold"])},
            "n_ref_range": [int(rr["n_ref"].min()), int(rr["n_ref"].max())]}

    # ---- normal states
    reach = st[st["frac_types_reached"] >= 0.5]
    invivo = reach[reach["kind"] == "GTEx tissue"]
    tmax = tm.loc[tm["tumour_median"].idxmax()]
    tsort = np.sort(tm["tumour_median"].to_numpy())
    out["states"] = {
        "n_states": int(len(st)), "n_samples": int(st["n"].sum()), "n_tumour_types": int(len(tm)),
        "n_tumours": int(sc["TCGA primary carcinomas (one per case)"]),
        "n_excluded": int(sc["excluded (lines, < 2 M reads)"]),
        "n_reach_half": int(len(reach)), "n_reach_half_not_adult_tissue": int(len(reach) - len(invivo)),
        "reach_half": reach["state"].tolist(),
        "adult_tissues": {s: int(k) for s, k in zip(invivo["state"], invivo["n_types_reached"])},
        "n_gtex_tissue_states": int((st["kind"] == "GTEx tissue").sum()),
        "n_reach_all": int((st["frac_types_reached"] == 1).sum()),
        "activated_T_median": r(st.loc[st["state"] == "SRA: activated_T", "median"].iloc[0]),
        "activated_T_n": int(st.loc[st["state"] == "SRA: activated_T", "n"].iloc[0]),
        "tumour_median_max": r(tmax["tumour_median"]), "tumour_median_max_type": tmax["project"],
        "tumour_median_min": r(tsort[0]), "half_threshold": r(tsort[len(tsort) // 2 - 1], 3),
        "n_gtex_samples": int(sc["GTEx samples"]), "n_sra_samples": int(sc["SRA samples"]),
        "n_sra_studies": int(sc["SRA studies"]), "n_sra_studies_in_states": int(sc["SRA studies in those states"]),
        "n_sra_runs_in_states": int(sc["SRA runs in those states"]), "n_adjacent": int(sc["TCGA adjacent normal (one per case)"]),
        "lung_n_types_reached": int(st.loc[st["state"] == "GTEx: Lung", "n_types_reached"].iloc[0]),
    }

    hs = pd.read_csv(RESULTS / "hpa_tissue_states.tsv", sep="\t")
    hr = hs[hs["frac_types_reached"] >= 0.5]
    out["hpa_tissue_states"] = {"n_tissues": int(len(hs)), "n_reach_half": int(len(hr)),
                                "reach_half": {t: int(k) for t, k in zip(hr["tissue"], hr["n_types_reached"])},
                                "reach_half_n_min": int(hr["n"].min()), "reach_half_n_max": int(hr["n"].max()),
                                "pooled_n_types_reached": int(st.loc[st["state"] == "SRA: hpa_tissues", "n_types_reached"].iloc[0])}

    # ---- ischaemic time
    ti = isch[isch["samples"] == "tissue only"]
    wi = isch[isch["samples"] == "with cultured cells"]
    top = ti.loc[ti["rho"].idxmax()]
    topw = wi.loc[wi["rho"].idxmax()]
    out["ischaemia"] = {"n_tissues": int(len(ti)), "max_rho": r(top["rho"]), "max_tissue": top["tissue"], "max_n": int(top["n"]),
                        "n_rho_gt_0_3": int((ti["rho"] > 0.3).sum()), "median_rho": r(ti["rho"].median()),
                        "with_cultured_max_rho": r(topw["rho"]), "with_cultured_max_tissue": topw["tissue"]}

    # ---- CPTAC proteins
    out["cptac"] = {c: {"n_pairs": int(cp.at[c, "n_pairs"]), "median_log2": r(cp.at[c, "median_d_isr"]),
                        "fold": r(cp.at[c, "fold_isr"], 1), "pct_tumour_higher": r(100 * cp.at[c, "frac_tumour_higher"], 0),
                        "n_proteins": int(cp.at[c, "n_isr_proteins"]),
                        "prolif_log2": r(cp.at[c, "median_d_prolif"]), "prolif_fold": r(2 ** cp.at[c, "median_d_prolif"], 1),
                        "eif2s1_log2": r(cp.at[c, "median_d_eif2s1"])} for c in cp.index}
    out["cptac_n_cohorts"] = int(len(cp))
    out["cptac_s51_cohorts"] = int(cp["s51_measured"].sum())
    out["cptac_n_proteins_range"] = [int(cp["n_isr_proteins"].min()), int(cp["n_isr_proteins"].max())]

    with open(HERE / "numbers.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    print(json.dumps({k: out[k] for k in ("paired", "no_atf3")}, indent=1)[:1500])


if __name__ == "__main__":
    main()
