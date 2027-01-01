"""Protein-level checks: the in vivo luminal cerebrovascular proteome of young mice (Shi et al. 2025, Supplementary
Table MOESM3; perfused, membrane-impermeable biotinylation) and HPA immunohistochemistry calls.

Also the brain-versus-peripheral endothelial surface proteome of Wu et al. 2026 (bioRxiv, Supplementary Table 1,
sheet "BEC vs. PEC differential surface protein expression": surface-biotinylated proteins of MACS-isolated mouse brain
and peripheral endothelial cells, logFC > 1.5 and P < 0.05; right-hand block, the brain-endothelium-specific subset).

Proteins are ranked by mean intensity in young mice (rank 1 = most abundant). Mouse gene names (the first of
semicolon-separated names that maps) are converted to human symbols with MGI one-to-one homologs. Ranks are reported
among all 1,080 proteins and among those whose human ortholog is in the union surface set.

Also from Wu et al. 2026 Supplementary Table 1: median log2 surface-protein intensities of ZIP10 and TfR1 in two cultured
human brain endothelial cell types (iCE-BEC and hcMEC/D3).
"""
import pandas as pd

from common import DL, RES, SHUTTLES, ZIP10, load_universe, surface_genes, write_tsv, write_json


def mgi_one_to_one():
    m = pd.read_csv(DL / "mgi" / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
    mouse = m[m["NCBI Taxon ID"] == "10090"][["DB Class Key", "Symbol"]]
    human = m[m["NCBI Taxon ID"] == "9606"][["DB Class Key", "Symbol"]]
    nm = mouse.groupby("DB Class Key").size()
    nh = human.groupby("DB Class Key").size()
    ok = set(nm[nm == 1].index) & set(nh[nh == 1].index)
    j = mouse[mouse["DB Class Key"].isin(ok)].merge(human, on="DB Class Key", suffixes=("_m", "_h"))
    return dict(zip(j["Symbol_m"], j["Symbol_h"]))


def main():
    m2h = mgi_one_to_one()
    lum = pd.read_excel(DL / "shi2025" / "shi2025_MOESM3_ESM.xlsx")
    if len(lum) != 1080:
        raise RuntimeError(f"expected 1,080 luminal proteins, found {len(lum)}")

    def human(names):
        for n in str(names).split(";"):
            if n in m2h:
                return m2h[n]
        return None

    lum["human"] = lum["Gene name"].map(human)
    lum = lum.sort_values(["meanYoungInt", "Gene name"], ascending=[False, True]).reset_index(drop=True)
    lum["rank_all"] = lum["meanYoungInt"].rank(ascending=False, method="min").astype(int)
    surf = surface_genes(load_universe(), "union")
    lum["surface"] = lum["human"].isin(surf)
    lum["rank_surface"] = lum.loc[lum["surface"], "meanYoungInt"].rank(ascending=False, method="min")
    sel = lum[lum["human"].isin([ZIP10] + SHUTTLES)][["human", "Gene name", "meanYoungInt", "rank_all", "rank_surface"]]
    write_tsv(sel, RES / "luminal_proteome_selected.tsv", sort="rank_all")
    z = sel.set_index("human")
    detected = [g for g in SHUTTLES if g in z.index]
    above = [g for g in detected if z.loc[g, "rank_all"] < z.loc[ZIP10, "rank_all"]]

    w = pd.read_excel(DL / "wu2026" / "wu2026_supplementary_table1.xlsx", sheet_name="BEC vs PEC, surface", header=None)
    wt = {}
    for tag, lo in (("all", 0), ("bec", 10)):
        t = w.iloc[2:, lo:lo + 8].copy()
        t.columns = w.iloc[1, lo:lo + 8].tolist()
        t = t.dropna(subset=["mouseAccession"])
        t["logFC"] = t["logFC"].astype(float)
        t = t[t["direction"] == "up"].sort_values(["logFC", "mouseGeneName"], ascending=[False, True])
        t = t.drop_duplicates("mouseGeneName").reset_index(drop=True)
        t["rank"] = t["logFC"].rank(ascending=False, method="min").astype(int)
        wt[tag] = t
    wb = wt["bec"]
    wsel = wb[wb["mouseGeneName"].isin([ZIP10] + SHUTTLES)][["mouseGeneName", "logFC", "FDR", "rank"]]
    write_tsv(wsel, RES / "wu2026_bec_vs_pec_selected.tsv", sort="rank")
    wz = wsel.set_index("mouseGeneName")

    # Cultured human brain endothelial cells (Wu et al. 2026, sheets "iCE BEC surface proteins" and "hcMECD3 surface
    # proteins"): median log2 label-free intensity of surface-biotinylated proteins, header in the second row.
    cult = {}
    for tag, sheet in (("ice_bec", "iCE BEC surface proteins"), ("hcmec_d3", "hcMECD3 surface proteins")):
        c = pd.read_excel(DL / "wu2026" / "wu2026_supplementary_table1.xlsx", sheet_name=sheet, header=1)
        val = [k for k in c.columns if str(k).startswith("median")]
        if len(val) != 1:
            raise RuntimeError(f"{sheet}: expected one median intensity column, found {val}")
        c = c.dropna(subset=["humanGeneName"])
        for g in (ZIP10, "TFRC"):
            v = c.loc[c["humanGeneName"] == g, val[0]].astype(float)
            if len(v) != 1:
                raise RuntimeError(f"{sheet}: expected one row for {g}, found {len(v)}")
            cult[f"{tag}_{g}"] = round(float(v.iloc[0]), 3)
        cult[f"{tag}_n_proteins"] = int(len(c))
        cult[f"{tag}_zip10_above_tfrc"] = bool(cult[f"{tag}_{ZIP10}"] > cult[f"{tag}_TFRC"])

    ihc = pd.read_csv(RES / "hpa_ihc.tsv", sep="\t")
    ctx = ihc[(ihc["Tissue"].str.contains("cerebral cortex", case=False)) &
              ihc["Cell type"].str.contains("endothelial", case=False)]
    marrow = ihc[ihc["Tissue"].str.contains("bone marrow", case=False)]
    n = {"lum_n_proteins": len(lum), "lum_n_surface": int(lum["surface"].sum()),
         "lum_zip10_rank": int(z.loc[ZIP10, "rank_all"]), "lum_zip10_rank_surface": int(z.loc[ZIP10, "rank_surface"]),
         "lum_tfrc_rank": int(z.loc["TFRC", "rank_all"]), "lum_n_shuttles_detected": len(detected),
         "lum_shuttles_missing": [g for g in SHUTTLES if g not in z.index],
         "lum_n_shuttles_above_zip10": len(above), "lum_shuttles_above_zip10": above,
         "lum_shuttle_ranks": {g: int(z.loc[g, "rank_all"]) for g in detected},
         "wu_n_bec_enriched": int(len(wb)), "wu_n_rows_up_all": int(len(wt["all"])),
         "wu_zip10_logfc": float(wz.loc[ZIP10, "logFC"]), "wu_zip10_fdr": float(wz.loc[ZIP10, "FDR"]),
         "wu_zip10_rank": int(wz.loc[ZIP10, "rank"]),
         "wu_shuttles_enriched": {g: float(wz.loc[g, "logFC"]) for g in SHUTTLES if g in wz.index},
         "wu_shuttles_absent": [g for g in SHUTTLES if g not in wz.index],
         "wu_cultured_surface_log2_median": cult,
         "ihc_cortex_ec": {g: lv for g, lv in zip(ctx["Gene name"], ctx["Level"])},
         "ihc_cortex_ec_reliability": {g: r for g, r in zip(ctx["Gene name"], ctx["Reliability"])},
         "ihc_marrow_zip10": sorted(set(marrow.loc[marrow["Gene name"] == ZIP10, "Level"])),
         "ihc_marrow_tfrc": sorted(set(marrow.loc[marrow["Gene name"] == "TFRC", "Level"]))}
    write_json(n, RES / "n09_protein.json")
    print(n)


if __name__ == "__main__":
    main()
