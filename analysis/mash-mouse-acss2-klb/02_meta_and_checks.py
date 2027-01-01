"""Meta-analysis, 1:1 ortholog cross-species background, SREBP2 dietary-cholesterol score,
and focal gene summary tables for analysis/mash-mouse-acss2-klb.

Reads per-dataset DE tables from DATA/mash-mouse-acss2-klb/work/ and writes small deterministic
tables under analysis/mash-mouse-acss2-klb/results/.
"""
import gzip

import numpy as np
import pandas as pd

from common import DL, GZ, RES, SREBP1_H, SREBP1_M, SREBP2_H, SREBP2_M, WORK

H_DISC = ["GSE135251", "GSE126848", "GSE48452", "GSE167523", "GSE130970", "GSE193066"]
H_INDEP = ["GSE162694_indep", "GSE213621_indep"]
M_DISC = [
    "GSE301751_GAN1", "GSE310507_GAN2", "GSE119340_dietNASH",
    "GSE120977_CDAHFD", "GSE156918_MCD", "GSE275176_HFHS", "GSE99010_WD_CCl4",
]
M_EXTRA = ["GSE256063_AMLN", "GSE316023_GAN_TA_wk23", "GSE316023_GAN_TN_wk23"]
M_MASH10 = M_DISC + M_EXTRA
M_CTRL = ["GSE110710_fructose", "GSE110710_dextrose"]
M_ARMS = ["GSE99010_ND_CCl4_arm", "GSE99010_WD_oil_arm"]  # single-factor arms of GSE99010, outside every meta-analysis

FOCAL_H = [
    "ACSS2", "KLB", "ACLY", "ME1", "ME2",
    "FASN", "ACACA", "SCD", "SREBF1",
    "SQLE", "HMGCR", "HMGCS1", "LDLR", "INSIG1", "IDI1",
    "COL1A1", "LUM", "TIMP1",
]
FOCAL_M = [
    "Acss2", "Klb", "Acly", "Me1", "Me2",
    "Fasn", "Acaca", "Scd1", "Srebf1",
    "Sqle", "Hmgcr", "Hmgcs1", "Ldlr", "Insig1", "Idi1",
    "Col1a1", "Lum", "Timp1",
]


def load_de(species, name):
    return pd.read_csv(WORK / f"{species}_{name}.tsv.gz", sep="\t", index_col=0)


def build_meta(species, names):
    dcts = {n: load_de(species, n) for n in names}
    genes = sorted(set().union(*[set(df.index) for df in dcts.values()]))
    mt = pd.DataFrame(index=genes)
    for n, df in dcts.items():
        for col in ("lfc", "p", "z", "z_adj_act", "z_adj_quies"):
            mt[f"{col}__{n}"] = df[col]
    for col in ("z", "z_adj_act", "z_adj_quies"):
        Z = mt[[f"{col}__{n}" for n in names]]
        mt[f"stouffer_{col}"] = Z.sum(axis=1) / np.sqrt(Z.notna().sum(axis=1).replace(0, np.nan))
    L = mt[[f"lfc__{n}" for n in names]]
    Z = mt[[f"z__{n}" for n in names]]
    mt["n_present"] = L.notna().sum(axis=1)
    mt["n_lfc_pos"] = (L > 0).sum(axis=1)
    mt["n_lfc_neg"] = (L < 0).sum(axis=1)
    mt["n_z_gt196"] = (Z > 1.96).sum(axis=1)
    mt["n_z_lt_m196"] = (Z < -1.96).sum(axis=1)
    mt["mean_lfc"] = L.mean(axis=1)
    mt["median_lfc"] = L.median(axis=1)
    mt.index.name = "symbol"
    return mt, dcts


def main():
    H6, hd = build_meta("human", H_DISC)
    H_all_d = dict(hd)
    for n in H_INDEP:
        H_all_d[n] = load_de("human", n)

    M7, md7 = build_meta("mouse", M_DISC)
    M10, md10 = build_meta("mouse", M_MASH10)
    M_all_d = dict(md10)
    for n in M_CTRL:
        M_all_d[n] = load_de("mouse", n)

    # 1. Focal gene per-dataset tables (human 8 cohorts, mouse 12 contrasts)
    h_rows = []
    for n in H_DISC + H_INDEP:
        df = H_all_d[n]
        grp = "discovery" if n in H_DISC else "independent"
        for g in FOCAL_H:
            if g in df.index:
                r = df.loc[g]
                h_rows.append(dict(
                    cohort=n, group=grp, gene=g,
                    n_case=int(r["n_case"]), n_ctrl=int(r["n_ctrl"]),
                    lfc=round(float(r["lfc"]), 4),
                    p=float(f"{float(r['p']):.4e}"),
                    z=round(float(r["z"]), 4),
                    z_adj_act=round(float(r["z_adj_act"]), 4),
                    z_adj_quies=round(float(r["z_adj_quies"]), 4),
                ))
    pd.DataFrame(h_rows).to_csv(RES / "human_focal.tsv", sep="\t", index=False)

    m_rows = []
    for n in M_MASH10 + M_CTRL:
        df = M_all_d[n]
        grp = "mash_discovery" if n in M_DISC else ("mash_extra" if n in M_EXTRA else "diet_control")
        for g in FOCAL_M:
            if g in df.index:
                r = df.loc[g]
                m_rows.append(dict(
                    model=n, group=grp, gene=g,
                    n_case=int(r["n_case"]), n_ctrl=int(r["n_ctrl"]),
                    lfc=round(float(r["lfc"]), 4),
                    p=float(f"{float(r['p']):.4e}"),
                    z=round(float(r["z"]), 4),
                    z_adj_act=round(float(r["z_adj_act"]), 4),
                    z_adj_quies=round(float(r["z_adj_quies"]), 4),
                ))
    pd.DataFrame(m_rows).to_csv(RES / "mouse_focal.tsv", sep="\t", index=False)

    # 2. Focal meta summary
    meta_rows = []
    for gh, gm in zip(FOCAL_H, FOCAL_M):
        rh = H6.loc[gh] if gh in H6.index else None
        rm7 = M7.loc[gm] if gm in M7.index else None
        rm10 = M10.loc[gm] if gm in M10.index else None
        meta_rows.append(dict(
            gene_h=gh, gene_m=gm,
            h6_stouffer_z=round(float(rh["stouffer_z"]), 4) if rh is not None else np.nan,
            h6_z_adj_act=round(float(rh["stouffer_z_adj_act"]), 4) if rh is not None else np.nan,
            h6_z_adj_quies=round(float(rh["stouffer_z_adj_quies"]), 4) if rh is not None else np.nan,
            h6_mean_lfc=round(float(rh["mean_lfc"]), 4) if rh is not None else np.nan,
            h6_n_pos=int(rh["n_lfc_pos"]) if rh is not None else 0,
            h6_n_sig_pos=int(rh["n_z_gt196"]) if rh is not None else 0,
            h6_n_present=int(rh["n_present"]) if rh is not None else 0,
            m7_stouffer_z=round(float(rm7["stouffer_z"]), 4) if rm7 is not None else np.nan,
            m7_mean_lfc=round(float(rm7["mean_lfc"]), 4) if rm7 is not None else np.nan,
            m7_n_pos=int(rm7["n_lfc_pos"]) if rm7 is not None else 0,
            m7_n_neg=int(rm7["n_lfc_neg"]) if rm7 is not None else 0,
            m10_stouffer_z=round(float(rm10["stouffer_z"]), 4) if rm10 is not None else np.nan,
            m10_mean_lfc=round(float(rm10["mean_lfc"]), 4) if rm10 is not None else np.nan,
            m10_median_lfc=round(float(rm10["median_lfc"]), 4) if rm10 is not None else np.nan,
            m10_n_neg=int(rm10["n_lfc_neg"]) if rm10 is not None else 0,
            m10_n_pos=int(rm10["n_lfc_pos"]) if rm10 is not None else 0,
            m10_n_present=int(rm10["n_present"]) if rm10 is not None else 0,
        ))
    meta_df = pd.DataFrame(meta_rows)
    meta_df.to_csv(RES / "focal_meta.tsv", sep="\t", index=False)

    # 3. 1:1 MGI ortholog cross-species background (same 1:1 class filter as meta comparison)
    hom = pd.read_csv(DL / "annot" / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
    hom = hom[["DB Class Key", "Common Organism Name", "Symbol"]]
    pairs = []
    for _, sub in hom.groupby("DB Class Key", sort=True):
        hs = sub[sub["Common Organism Name"] == "human"]["Symbol"].tolist()
        ms = sub[sub["Common Organism Name"].str.startswith("mouse")]["Symbol"].tolist()
        if len(hs) == 1 and len(ms) == 1:
            pairs.append((hs[0], ms[0]))
    P = pd.DataFrame(pairs, columns=["gene_h", "gene_m"]).drop_duplicates()
    P = P[P["gene_h"].isin(H6.index) & P["gene_m"].isin(M7.index)]
    P = P[(H6.loc[P["gene_h"], "n_present"].values >= 5) & (M7.loc[P["gene_m"], "n_present"].values >= 6)]
    X = pd.DataFrame({
        "gene_h": P["gene_h"].values,
        "gene_m": P["gene_m"].values,
        "Hz": H6.loc[P["gene_h"], "stouffer_z"].values,
        "Hlfc": H6.loc[P["gene_h"], "mean_lfc"].values,
        "Mz": M7.loc[P["gene_m"], "stouffer_z"].values,
        "Mlfc": M7.loc[P["gene_m"], "mean_lfc"].values,
    })
    X["gap_z"] = X["Hz"] - X["Mz"]
    X["rank_gap_z"] = X["gap_z"].rank(ascending=False, method="min").astype(int)
    X["in_inversion_box"] = (X["Hz"] >= 2.0) & (X["Mz"] <= -4.0)
    X["in_reverse_box"] = (X["Hz"] <= -2.0) & (X["Mz"] >= 4.0)
    X = X.sort_values(["rank_gap_z", "gene_h"]).reset_index(drop=True)
    X.to_csv(RES / "ortholog_background.tsv.gz", sep="\t", index=False, float_format="%.5g", compression=GZ)

    n_orth = len(X)
    n_box = int(X["in_inversion_box"].sum())
    n_rbox = int(X["in_reverse_box"].sum())
    rho_hm = float(X["Hz"].corr(X["Mz"], method="spearman"))

    bg_stats = dict(
        n_orthologs=n_orth,
        spearman_hz_mz=round(rho_hm, 4),
        n_inversion_box=n_box,
        pct_inversion_box=round(100.0 * n_box / n_orth, 4),
        n_reverse_box=n_rbox,
        pct_reverse_box=round(100.0 * n_rbox / n_orth, 4),
    )
    for g in ("ACLY", "ACSS2", "KLB", "SQLE", "IDI1", "TM7SF2"):
        r = X[X["gene_h"] == g].iloc[0]
        bg_stats[f"rank_{g}"] = int(r["rank_gap_z"])
        bg_stats[f"gap_z_{g}"] = round(float(r["gap_z"]), 4)
    pd.DataFrame([bg_stats]).to_csv(RES / "background_summary.tsv", sep="\t", index=False)

    # 4. SREBP2 dietary-cholesterol score & SREBP1c lipogenic score across mouse models and human cohorts
    # Cholesterol in each MASH diet, % by weight, from the diet descriptions: GAN (D09100310) and AMLN-type
    # (D09100301) diets 2% (Research Diets; GSE119340 protocol "D09100301", Wang et al. 2019 Mol Metab methods "2%
    # cholesterol"); Western diet TD.120528 1.25% (Tsuchida et al. 2018 J Hepatol methods); HFHS TD.88137 0.2% total
    # (GSE275176 protocol, checked below); CDAHFD and MCD diets have no added cholesterol.
    diet_chol_pct = {"GSE301751_GAN1": 2.0, "GSE310507_GAN2": 2.0, "GSE119340_dietNASH": 2.0, "GSE99010_WD_CCl4": 1.25,
                     "GSE256063_AMLN": 2.0, "GSE316023_GAN_TA_wk23": 2.0, "GSE316023_GAN_TN_wk23": 2.0,
                     "GSE275176_HFHS": 0.2, "GSE120977_CDAHFD": 0.0, "GSE156918_MCD": 0.0}
    if set(diet_chol_pct) != set(M_MASH10):
        raise RuntimeError("diet cholesterol table does not cover the 10 mouse MASH datasets")
    with gzip.open(DL / "mouse" / "GSE275176_series_matrix.txt.gz", "rt") as fh:
        if "0.2% of total cholesterol" not in fh.read():
            raise RuntimeError("GSE275176 series matrix no longer states 0.2% total cholesterol for TD.88137")
    chol_models = {n for n, pct in diet_chol_pct.items() if pct >= 1.0}
    low_chol_models = {n for n, pct in diet_chol_pct.items() if 0.0 < pct < 1.0}
    sc_rows = []
    for n in M_MASH10 + M_CTRL:
        df = M_all_d[n]
        s2 = float(df.reindex(SREBP2_M)["lfc"].mean())
        s1 = float(df.reindex(SREBP1_M)["lfc"].mean())
        diet_cat = (
            "cholesterol_mash" if n in chol_models
            else "low_chol_mash" if n in low_chol_models
            else ("no_chol_mash" if n in M_MASH10 else "chow_control")
        )
        sc_rows.append(dict(
            dataset=n, species="mouse", category=diet_cat, diet_chol_pct=diet_chol_pct.get(n, np.nan),
            srebp2_score=round(s2, 4), srebp1_score=round(s1, 4),
            acss2_lfc=round(float(df.loc["Acss2", "lfc"]), 4),
            klb_lfc=round(float(df.loc["Klb", "lfc"]), 4),
            acly_lfc=round(float(df.loc["Acly", "lfc"]), 4),
            fasn_lfc=round(float(df.loc["Fasn", "lfc"]), 4),
            sqle_lfc=round(float(df.loc["Sqle", "lfc"]), 4),
            me2_lfc=round(float(df.loc["Me2", "lfc"]), 4),
            col1a1_lfc=round(float(df.loc["Col1a1", "lfc"]), 4),
        ))
    for n in H_DISC + H_INDEP:
        df = H_all_d[n]
        s2 = float(df.reindex(SREBP2_H)["lfc"].mean())
        s1 = float(df.reindex(SREBP1_H)["lfc"].mean())
        sc_rows.append(dict(
            dataset=n, species="human", category="human_disc" if n in H_DISC else "human_indep",
            srebp2_score=round(s2, 4), srebp1_score=round(s1, 4),
            acss2_lfc=round(float(df.loc["ACSS2", "lfc"]), 4),
            klb_lfc=round(float(df.loc["KLB", "lfc"]), 4),
            acly_lfc=round(float(df.loc["ACLY", "lfc"]), 4),
            fasn_lfc=round(float(df.loc["FASN", "lfc"]), 4),
            sqle_lfc=round(float(df.loc["SQLE", "lfc"]), 4),
            me2_lfc=round(float(df.loc["ME2", "lfc"]), 4),
            col1a1_lfc=round(float(df.loc["COL1A1", "lfc"]), 4),
        ))
    sc_df = pd.DataFrame(sc_rows)
    sc_df.to_csv(RES / "cholesterol_scores.tsv", sep="\t", index=False)

    # GSE99010 arms: injury alone (normal diet + CCl4) and diet alone (Western diet + oil), each against normal diet + oil
    arm_rows = []
    for n in ["GSE99010_WD_CCl4"] + M_ARMS:
        df = load_de("mouse", n)
        arm_rows.append(dict(
            contrast=n, n_case=int(df["n_case"].iloc[0]), n_ctrl=int(df["n_ctrl"].iloc[0]),
            srebp2_score=round(float(df.reindex(SREBP2_M)["lfc"].mean()), 4),
            acss2_lfc=round(float(df.loc["Acss2", "lfc"]), 4),
            klb_lfc=round(float(df.loc["Klb", "lfc"]), 4),
            acly_lfc=round(float(df.loc["Acly", "lfc"]), 4),
        ))
    pd.DataFrame(arm_rows).to_csv(RES / "gse99010_arms.tsv", sep="\t", index=False)

    m10_sc = sc_df[sc_df["dataset"].isin(M_MASH10)]
    corr_rows = []
    for g in ("acly_lfc", "acss2_lfc", "klb_lfc", "fasn_lfc"):
        r_p = float(m10_sc["srebp2_score"].corr(m10_sc[g], method="pearson"))
        r_s = float(m10_sc["srebp2_score"].corr(m10_sc[g], method="spearman"))
        corr_rows.append(dict(gene=g.replace("_lfc", ""), pearson=round(r_p, 4), spearman=round(r_s, 4)))
    pd.DataFrame(corr_rows).to_csv(RES / "srebp2_correlations.tsv", sep="\t", index=False)

    print("=== FOCAL META ===")
    print(meta_df[["gene_h", "h6_stouffer_z", "h6_n_pos", "h6_n_sig_pos", "m7_stouffer_z", "m10_n_neg", "m10_median_lfc"]].to_string(index=False))
    print("\n=== BACKGROUND ===")
    print(bg_stats)
    print("\n=== SREBP2 CORRELATIONS (10 mouse MASH) ===")
    print(pd.DataFrame(corr_rows).to_string(index=False))
    print("\n=== CHOLESTEROL SCORES (mouse) ===")
    print(sc_df[sc_df["species"] == "mouse"][["dataset", "category", "srebp2_score", "acly_lfc", "acss2_lfc", "klb_lfc", "fasn_lfc"]].to_string(index=False))


if __name__ == "__main__":
    main()
