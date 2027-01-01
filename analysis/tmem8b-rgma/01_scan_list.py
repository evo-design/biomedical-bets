"""List the studies read at the TMEM8B locus: RGMA, RGMB, and hemojuvelin (HJV) in two publications.

Inputs: the GWAS Catalog study list of Loya et al. 2025 (UK Biobank plasma Olink, dl/gwascat/studies_39789286.tsv) and
the bulk study table of the December 8, 2026 release, for Western et al. 2024 (cerebrospinal fluid SomaScan, PubMed
39528825) and for the African-ancestry plasma SomaScan RGMA study of Yang et al. 2025 (PubMed 40789849). Outputs:
results/scan_set_loya.tsv, results/scan_set_csf.tsv, and results/scan_set_afr.tsv (accession, trait, protein, url), read
by fetch_data.sh scan."""
import sys

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/tmem8b-rgma"
DL = DATA / "tmem8b-rgma/dl/gwascat"
LOYA = {"RGMA protein levels": "RGMA", "RGMB protein levels": "RGMB", "HJV protein levels": "HJV"}
CSF = {"Repulsive guidance molecule A levels": "RGMA", "RGM domain family member B levels": "RGMB",
       "Hemojuvelin levels": "HJV"}
AFR = {"Repulsive guidance molecule A protein level": "RGMA"}


def pick(src, traits):
    st = pd.read_csv(src, sep="\t", dtype=str) if not isinstance(src, pd.DataFrame) else src
    sel = st[st.trait.isin(traits)].copy()
    if sorted(sel.trait) != sorted(traits):
        raise SystemExit(f"expected one study for each of {sorted(traits)}, found {sel.trait.tolist()}")
    sel["protein"] = sel.trait.map(traits)
    return sel.sort_values("accession")[["accession", "trait", "protein", "url"]]


def bulk(pmid, ancestry=None):
    st = pd.read_csv(DL / "gwas-catalog-download-studies-v1.0.3.1.tsv", sep="\t", dtype=str)
    st = st[st["PUBMED ID"] == pmid]
    if ancestry is not None:   # Yang et al. 2025 analysed each ancestry separately
        st = st[st["INITIAL SAMPLE SIZE"].fillna("").str.contains(ancestry)]
    if st.empty:
        raise SystemExit(f"no studies of PubMed {pmid} ({ancestry}) in the bulk study table")
    return st.rename(columns={"STUDY ACCESSION": "accession", "DISEASE/TRAIT": "trait", "SUMMARY STATS LOCATION": "url"})


def main():
    (A / "results").mkdir(exist_ok=True)
    for name, src, traits in [("loya", DL / "studies_39789286.tsv", LOYA), ("csf", bulk("39528825"), CSF),
                              ("afr", bulk("40789849", "African"), AFR)]:
        sel = pick(src, traits)
        sel.to_csv(A / f"results/scan_set_{name}.tsv", sep="\t", index=False)
        print(name, sel[["accession", "protein"]].to_string(index=False), sep="\n")


if __name__ == "__main__":
    main()
