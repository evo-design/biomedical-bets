"""Human Protein Atlas (release 26): microglia against peripheral myeloid cell types, and sorted blood immune cells.

Inputs: PUBLIC/data/hpa/rna_single_cell_type.tsv.zip (nCPM per cell type) and rna_immune_cell.tsv.zip (nTPM per sorted
blood cell type). The HPA labels its brain cell types, microglia among them, as single-nucleus data, and its peripheral
myeloid cell types come from single-cell data, so the ratio below compares nuclei with whole cells. hpa_capture.tsv
checks this from the values themselves: nuclei carry little of the short, abundant cytoplasmic transcripts (FTL, ACTB,
AIF1, TYROBP, FCER1G), so microglia should have a small fraction of the Kupffer-cell level of those genes.
Outputs: results/hpa_single_cell_type.tsv, results/hpa_myeloid_values.tsv, results/hpa_top_cell_types.tsv,
results/hpa_capture.tsv, results/hpa_immune_cell.tsv.
"""
import zipfile

import pandas as pd

from common import HPA, RES, PSEUDO, GENES as ALL_GENES

GENES = ["RASGEF1C", "TREM2", "CD33", "SIGLEC11", "P2RY12", "CX3CR1"]
# Peripheral myeloid cell types of the HPA single-cell type table (all myeloid labels except microglia).
PERIPH = ["basophils", "cdcs", "hofbauer cells", "kupffer cells", "macrophages", "mast cells", "monocyte progenitors",
          "monocytes", "neutrophil progenitors", "neutrophils", "pdcs"]
BLOOD_MYELOID = ["classical monocyte", "intermediate monocyte", "non-classical monocyte", "myeloid DC", "neutrophil",
                 "basophil", "eosinophil", "plasmacytoid DC"]


def read_zip(path):
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        if len(names) != 1:
            raise SystemExit(f"unexpected members in {path}: {names}")
        return pd.read_csv(z.open(names[0]), sep="\t")


def main():
    RES.mkdir(exist_ok=True)
    sct = read_zip(HPA / "rna_single_cell_type.tsv.zip")
    cts = set(sct["Cell type"])
    miss = [c for c in PERIPH + ["microglia"] if c not in cts]
    if miss:
        raise SystemExit(f"cell types missing from the HPA table: {miss}")
    piv = sct[sct["Gene name"].isin(GENES)].pivot_table(index="Gene name", columns="Cell type", values="nCPM")
    rows, vals = [], []
    for g in GENES:
        s = piv.loc[g]
        pm = s[PERIPH]
        rank = int((s > s["microglia"]).sum()) + 1
        rows.append(dict(gene=g, microglia_nCPM=s["microglia"], periph_max_nCPM=pm.max(), periph_max_type=pm.idxmax(),
                         ratio=(s["microglia"] + PSEUDO) / (pm.max() + PSEUDO), microglia_rank=rank,
                         n_cell_types=int(s.notna().sum())))
        for c in ["microglia"] + PERIPH:
            vals.append(dict(gene=g, cell_type=c, nCPM=s[c]))
    pd.DataFrame(rows).to_csv(RES / "hpa_single_cell_type.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(vals).to_csv(RES / "hpa_myeloid_values.tsv", sep="\t", index=False)
    cap = sct[sct["Gene name"].isin(ALL_GENES)].pivot_table(index="Gene name", columns="Cell type", values="nCPM")
    cap = cap[["microglia", "kupffer cells", "macrophages", "monocytes"]].reindex(sorted(ALL_GENES))
    if cap.isna().any().any():
        raise SystemExit(f"genes missing from the HPA table: {cap.index[cap.isna().any(axis=1)].tolist()}")
    cap.columns = ["microglia_nCPM", "kupffer_nCPM", "macrophages_nCPM", "monocytes_nCPM"]
    cap["microglia_over_kupffer"] = (cap.microglia_nCPM + PSEUDO) / (cap.kupffer_nCPM + PSEUDO)
    cap.rename_axis("gene").to_csv(RES / "hpa_capture.tsv", sep="\t", float_format="%.6g")
    top = (sct[sct["Gene name"] == "RASGEF1C"].sort_values(["nCPM", "Cell type"], ascending=[False, True])
           .head(10)[["Cell type", "nCPM"]])
    top.to_csv(RES / "hpa_top_cell_types.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).round(3).to_string())
    print(top.to_string())

    imm = read_zip(HPA / "rna_immune_cell.tsv.zip")
    imm = imm[imm["Gene name"].isin(GENES)].pivot_table(index="Immune cell", columns="Gene name", values="nTPM")
    miss = [c for c in BLOOD_MYELOID if c not in imm.index]
    if miss:
        raise SystemExit(f"blood cell types missing: {miss}")
    imm = imm.sort_index()
    imm["myeloid"] = imm.index.isin(BLOOD_MYELOID)
    imm.to_csv(RES / "hpa_immune_cell.tsv", sep="\t")
    print(imm[imm.myeloid].to_string())


if __name__ == "__main__":
    main()
