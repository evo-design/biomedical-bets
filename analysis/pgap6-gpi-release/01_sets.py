"""Define the UK Biobank Olink proteins whose summary statistics are read at the PGAP6 variants.

Inputs: the GWAS Catalog study list of Loya et al. 2025 (dl/gwascat/studies_39789286.tsv), the UniProt reviewed human
proteome (dl/uniprot/human_sp.tsv.gz), and Table 1 of Lee et al. 2020 (results/lee2020_table1.tsv, from 00_lee_table.py).

The read set is: every GPI-anchored Olink protein (UniProt lipidation or keyword "GPI-anchor"), every protein graded in
Table 1 that Olink measures, the proteins named in the analysis (targets near PGAP6 in the GWAS Catalog and the PDIA2
pancreatic set), and a background of 200 Olink proteins drawn at random (numpy seed 29) from those that are neither
GPI-anchored nor graded in Table 1.

Outputs: results/olink_panel.tsv (every Olink protein trait with its genes, GPI status, and read-set role) and
results/scan_set.tsv (accession and folder of the read set, for fetch_data.sh scan)."""
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pgap6-gpi-release"
DL = DATA / "pgap6-gpi-release/dl"
RES = A / "results"
RES.mkdir(exist_ok=True)

NAMED = ["CNTN1", "CNTN3", "NCAM2", "LYPD3", "CFC1", "EFNA1", "EFNA4", "ART3", "UMOD", "PRSS8", "TCTN3", "CD6",
         "TDGF1", "PDIA2", "AMY2A", "AMY2B", "CELA2A", "CELA3A", "CPB1", "CTRC", "PLA2G1B", "SERPINI2", "KIRREL2"]
N_BACKGROUND, SEED = 200, 29


def gpi_map():
    up = pd.read_csv(DL / "uniprot/human_sp.tsv.gz", sep="\t", dtype=str).fillna("")
    up["gpi_lipid"] = up["Lipidation"].str.contains("GPI-anchor")
    up["gpi_kw"] = up["Keywords"].str.contains("GPI-anchor")
    m = {}
    for _, r in up.iterrows():   # primary names first, then synonyms (CRIPTO carries TDGF1 as a synonym)
        m.setdefault(r["Gene Names (primary)"].upper(), (bool(r.gpi_lipid), bool(r.gpi_kw), r["Entry"]))
    for _, r in up.iterrows():
        for s in r["Gene Names (synonym)"].split():
            m.setdefault(s.upper(), (bool(r.gpi_lipid), bool(r.gpi_kw), r["Entry"]))
    return m


def main():
    st = pd.read_csv(DL / "gwascat/studies_39789286.tsv", sep="\t", dtype=str)
    st = st[st.trait.str.endswith(" protein levels")].copy()
    st["genes"] = st.trait.str.replace(" protein levels$", "", regex=True).str.split(" or ").apply(
        lambda g: [x.replace(" ", "-") for x in g])
    st["protein"] = st.genes.str.join("/")
    m = gpi_map()
    st["gpi"] = st.genes.apply(lambda g: any(m.get(x.upper(), (False, False, ""))[0] for x in g))
    st["gpi_any"] = st.genes.apply(lambda g: any(any(m.get(x.upper(), (False, False, ""))[:2]) for x in g))
    st["uniprot"] = st.genes.apply(lambda g: ";".join(m[x.upper()][2] for x in g if x.upper() in m))
    lee = pd.read_csv(RES / "lee2020_table1.tsv", sep="\t", dtype=str)
    lee_genes = set(lee.gene)
    st["lee_class"] = st.genes.apply(
        lambda g: next((lee.set_index("gene").sensitivity[x] for x in g if x in lee_genes), ""))
    st["role"] = ""
    st.loc[st.genes.apply(lambda g: any(x in NAMED for x in g)), "role"] = "named"
    st.loc[(st.role == "") & (st.lee_class != ""), "role"] = "lee"
    st.loc[(st.role == "") & st.gpi_any, "role"] = "gpi"
    # background: drawn from the proteins that are neither GPI-anchored nor graded in Table 1, independently of the
    # named list, so that the same draw serves every analysis that uses this rule
    pool = st[~st.gpi_any & (st.lee_class == "")].sort_values("accession")
    rng = np.random.default_rng(SEED)
    pick = set(rng.choice(pool.accession.to_numpy(), size=N_BACKGROUND, replace=False))
    st["background"] = st.accession.isin(pick)
    st = st.sort_values("accession")
    out = st[["accession", "protein", "uniprot", "gpi", "gpi_any", "lee_class", "role", "background", "url"]]
    out.to_csv(RES / "olink_panel.tsv", sep="\t", index=False)
    sel = out[(out.role != "") | out.background]
    sel[["accession", "protein", "url"]].rename(columns={"protein": "trait"}).to_csv(
        RES / "scan_set.tsv", sep="\t", index=False)
    print(f"Olink protein traits {len(out)}; GPI (lipidation) {int(out.gpi.sum())}; GPI (lipidation or keyword) "
          f"{int(out.gpi_any.sum())}; read set {len(sel)}: {sel.role.value_counts().to_dict()}, background {int(sel.background.sum())}")


if __name__ == "__main__":
    main()
