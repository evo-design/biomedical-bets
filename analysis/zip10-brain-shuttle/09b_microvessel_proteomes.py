"""ZIP10 protein next to TfR1 and the other shuttle receptors in two public proteomes of isolated human brain
microvessels.

Zhou et al. 2025 (Scientific Reports, supplementary table MOESM3, sheet "Protein_list_with_correlation"): label-free
global proteome of brain microvessels from 34 human brains (17 fetal to infant, 10 child and adult, 7 over 60 years),
protein abundance in fmol per microgram of protein (total protein approach) per sample; the row
"Razor.unique.peptides" gives the number of peptides behind each protein.

Ogata et al. 2024 (Fluids and Barriers of the CNS, Additional file 2, Tables S4 and S6): SWATH-MS of brain
microvessel fractions ("Bcap 1-4") isolated from frozen human brain; S6 lists proteins quantified in both whole tissue
and microvessels, S4 those quantified in microvessels only. Values are the authors' protein-level quantities; UniProt
accessions identify the proteins.

For each data set: ZIP10/TfR1 per sample, the number of samples with ZIP10 below TfR1, and each control's median (Zhou)
or mean (Ogata) relative to TfR1. Rank 1 = most abundant protein.
"""
import numpy as np
import pandas as pd

from common import DL, RES, SHUTTLES, ZIP10, write_tsv, write_json

# UniProt accessions (Swiss-Prot) for the Ogata tables.
ACC = {"SLC39A10": "Q9ULF5", "TFRC": "P02786", "INSR": "P06213", "IGF1R": "P08069", "SLC3A2": "P08195",
       "BSG": "P35613", "SLC2A1": "P11166", "ALPL": "P05186", "LRP1": "Q07954"}


def zhou():
    f = DL / "zhou2025" / "41598_2025_31224_MOESM3_ESM.xlsx"
    d = pd.read_excel(f, sheet_name="Protein_list_with_correlation", header=0)
    d = d.rename(columns={d.columns[0]: "row"})
    info = pd.read_excel(f, sheet_name="sample information", header=0)
    info = info.rename(columns={info.columns[0]: "row"}).dropna(subset=["Age Group"])
    s = d[d["type"] == "Sample"].set_index("row")
    if len(s) != 34 or set(s.index) != set(info["row"]):
        raise RuntimeError(f"expected 34 samples matching the sample sheet, found {len(s)}")
    pep = d[d["row"] == "Razor.unique.peptides"].set_index("row")
    prot = [c for c in s.columns if c not in ("Postnatal.Age.days.", "type")]
    X = s[prot].apply(pd.to_numeric, errors="coerce")
    med = X.median()
    # Columns with a ".1" suffix are pandas' renaming of repeated gene names; rank among unique protein columns.
    rank = med.rank(ascending=False, method="min")
    grp = info.set_index("row")["Age Group"].reindex(X.index)
    ratio = X[ZIP10] / X["TFRC"]
    per = pd.DataFrame({"sample": X.index, "age_group": grp.to_numpy(), "ZIP10": X[ZIP10].to_numpy(),
                        "TfR1": X["TFRC"].to_numpy(), "INSR": X["INSR"].to_numpy(), "IGF1R": X["IGF1R"].to_numpy(),
                        "zip10_over_tfr1": ratio.to_numpy()})
    write_tsv(per, RES / "zhou2025_per_sample.tsv", sort="sample")
    sel = pd.DataFrame({"symbol": [ZIP10] + SHUTTLES})
    sel["median_fmol_ug"] = sel["symbol"].map(med)
    sel["rank"] = sel["symbol"].map(rank)
    sel["n_peptides"] = sel["symbol"].map(pep.iloc[0] if len(pep) else pd.Series(dtype=float))
    sel["median_over_tfr1"] = sel["symbol"].map(lambda g: float((X[g] / X["TFRC"]).median()) if g in X else np.nan)
    sel["n_below_tfr1"] = sel["symbol"].map(lambda g: int((X[g] < X["TFRC"]).sum()) if g in X else -1)
    write_tsv(sel, RES / "zhou2025_selected.tsv")
    adult = grp.isin(["Adult", "Elderly"]).to_numpy()
    return {"n_samples": int(len(X)), "n_proteins": int(len(prot)),
            "age_groups": grp.value_counts().sort_index().to_dict(),
            "zip10_median": float(med[ZIP10]), "tfr1_median": float(med["TFRC"]),
            "zip10_rank": int(rank[ZIP10]), "tfr1_rank": int(rank["TFRC"]),
            "zip10_over_tfr1_median": float(ratio.median()), "zip10_over_tfr1_min": float(ratio.min()),
            "zip10_over_tfr1_max": float(ratio.max()), "n_zip10_below_tfr1": int((ratio < 1).sum()),
            "zip10_over_tfr1_median_child_adult_elderly": float(ratio[adult].median()),
            "n_child_adult_elderly": int(adult.sum()),
            "zip10_peptides": int(pep[ZIP10].iloc[0]), "tfr1_peptides": int(pep["TFRC"].iloc[0]),
            "insr_median": float(med["INSR"]), "igf1r_median": float(med["IGF1R"]),
            "insr_over_tfr1_median": float((X["INSR"] / X["TFRC"]).median()),
            "igf1r_over_tfr1_median": float((X["IGF1R"] / X["TFRC"]).median()),
            "n_zip10_above_insr": int((X[ZIP10] > X["INSR"]).sum()),
            "n_zip10_above_igf1r": int((X[ZIP10] > X["IGF1R"]).sum())}


def ogata():
    f = DL / "ogata2024" / "12987_2024_609_MOESM2_ESM.xlsx"
    bc = ["Bcap 1", "Bcap 2", "Bcap 3", "Bcap 4"]
    parts = []
    for sheet in ("Table S4", "Table S6"):
        t = pd.read_excel(f, sheet_name=sheet, header=1)
        t.columns = [str(c).replace("\n", " ").strip() for c in t.columns]
        if not set(bc) <= set(t.columns):
            raise RuntimeError(f"{sheet}: microvessel columns missing")
        parts.append(t[["Accession", "Protein name"] + bc].assign(table=sheet))
    a = pd.concat(parts, ignore_index=True).dropna(subset=["Accession"])
    for c in bc:
        a[c] = pd.to_numeric(a[c], errors="coerce")
    a = a.dropna(subset=bc, how="all").reset_index(drop=True)
    a["mean"] = a[bc].mean(axis=1)
    a["rank"] = a["mean"].rank(ascending=False, method="min")
    rows = []
    for g, acc in ACC.items():
        m = a[a["Accession"].astype(str).str.split(r"[;|, ]").map(lambda xs: acc in xs)]
        if len(m) > 1:
            raise RuntimeError(f"{g}: {len(m)} rows for {acc}")
        if len(m) == 0:
            rows.append({"symbol": g, "accession": acc})
            continue
        r = m.iloc[0]
        rows.append({"symbol": g, "accession": acc, "table": r["table"], "mean": r["mean"], "rank": int(r["rank"]),
                     **{c.replace(" ", "_").lower(): r[c] for c in bc}})
    sel = pd.DataFrame(rows).set_index("symbol")
    t = sel.loc["TFRC"]
    sel["mean_over_tfr1"] = sel["mean"] / t["mean"]
    write_tsv(sel.reset_index(), RES / "ogata2024_selected.tsv")
    z = sel.loc[ZIP10]
    per = np.array([z[c.replace(" ", "_").lower()] / t[c.replace(" ", "_").lower()] for c in bc], dtype=float)
    return {"n_fractions": len(bc), "n_proteins": int(len(a)), "zip10_mean": float(z["mean"]),
            "tfr1_mean": float(t["mean"]), "zip10_rank": int(z["rank"]), "tfr1_rank": int(t["rank"]),
            "zip10_over_tfr1_ratio_of_means": float(z["mean"] / t["mean"]),
            "zip10_over_tfr1_per_fraction_min": float(per.min()), "zip10_over_tfr1_per_fraction_max": float(per.max()),
            "n_zip10_below_tfr1": int((per < 1).sum()),
            "insr_over_tfr1": float(sel.loc["INSR", "mean_over_tfr1"]),
            "igf1r_over_tfr1": float(sel.loc["IGF1R", "mean_over_tfr1"])}


def main():
    n = {"zhou2025": zhou(), "ogata2024": ogata()}
    z, o = n["zhou2025"], n["ogata2024"]
    n["zip10_over_tfr1_pct_low"] = 100 * min(z["zip10_over_tfr1_median"], o["zip10_over_tfr1_ratio_of_means"])
    n["zip10_over_tfr1_pct_high"] = 100 * max(z["zip10_over_tfr1_median"], o["zip10_over_tfr1_ratio_of_means"])
    write_json(n, RES / "n09b_microvessel.json")
    for k, v in n.items():
        print(k, v)


if __name__ == "__main__":
    main()
