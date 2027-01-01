"""Step 02: the cell-surface gene set and its normal-tissue expression.

SURFY in silico surfaceome genes labelled "surface" are mapped to current HGNC symbols (through UniProt accession, then
symbol) and to Human Protein Atlas v26 genes (Ensembl id, then any current, previous or alias symbol). The ten control
genes are added when SURFY does not label them "surface" (KLK2 and CA9). Writes, under DATA/replaceable-lineages/
intermediate/: surface_genes.tsv (symbol, HPA id, synonyms), hpa_sc_surface.parquet (genes x 154 single-cell types,
nCPM) and hpa_tissue_surface.parquet (genes x consensus tissues, nTPM).
"""
import pandas as pd

from common import (HPA_SC, HPA_TISSUE, HGNC, SURFY, INTER, CONTROLS_POS, CONTROLS_NEG, check_md5, read_hpa)


def main():
    INTER.mkdir(parents=True, exist_ok=True)
    for p in (HPA_SC, HPA_TISSUE, HGNC, SURFY):
        check_md5(p)
    sf = pd.read_excel(SURFY, sheet_name="in silico surfaceome only", header=1)
    sf = sf[sf["Surfaceome Label"] == "surface"]
    surf = sf[["UniProt gene", "Ensembl gene", "UniProt accession"]].dropna(subset=["UniProt gene"]).copy()
    surf.columns = ["symbol", "ensg", "uniprot"]
    print("SURFY surface entries:", len(surf))

    hg = pd.read_csv(HGNC, sep="\t", low_memory=False,
                     usecols=["symbol", "ensembl_gene_id", "uniprot_ids", "prev_symbol", "alias_symbol"])
    uni2row, sym2row = {}, {}
    for _, r in hg.iterrows():
        for u in str(r["uniprot_ids"]).split("|"):
            if u and u != "nan":
                uni2row[u] = r
        sym2row[r["symbol"]] = r
    cur_sym, cur_ensg, synonyms = [], [], []
    for _, r in surf.iterrows():
        h = uni2row.get(r["uniprot"])
        if h is None:
            h = sym2row.get(r["symbol"])
        if h is not None:
            cs, ce = h["symbol"], h["ensembl_gene_id"]
            syn = [cs, r["symbol"]] + [s for s in str(h["prev_symbol"]).split("|") if s and s != "nan"] \
                + [s for s in str(h["alias_symbol"]).split("|") if s and s != "nan"]
        else:
            cs, ce, syn = r["symbol"], r["ensg"], [r["symbol"]]
        cur_sym.append(cs)
        cur_ensg.append(ce if isinstance(ce, str) else r["ensg"])
        synonyms.append(syn)
    surf["sym"], surf["ensg2"], surf["syn"] = cur_sym, cur_ensg, synonyms
    surf = surf.drop_duplicates("sym")
    print("unique current symbols:", len(surf))

    sc = read_hpa(HPA_SC)
    tc = read_hpa(HPA_TISSUE)
    scp = sc.pivot_table(index="Gene", columns="Cell type", values="nCPM", aggfunc="max")
    tcp = tc.pivot_table(index="Gene", columns="Tissue", values="nTPM", aggfunc="max")
    print("HPA single-cell types:", scp.shape[1], "| consensus tissues:", tcp.shape[1])
    hpa_name = sc.drop_duplicates("Gene").set_index("Gene")["Gene name"]
    name2ensg = {v: k for k, v in hpa_name.items()}

    def hpa_id(row):
        for e in [row["ensg2"], row["ensg"]]:
            if isinstance(e, str) and e in scp.index:
                return e
        for s in row["syn"]:
            if s in name2ensg:
                return name2ensg[s]
        return None

    surf["hpa"] = surf.apply(hpa_id, axis=1)
    print("with HPA single-cell data:", int(surf["hpa"].notna().sum()))
    genes = surf.dropna(subset=["hpa"]).set_index("sym")
    genes["in_surfy"] = True
    extra = []
    for g in list(CONTROLS_POS) + CONTROLS_NEG:
        if g not in genes.index:
            e = name2ensg[g]   # raises if HPA lacks a control gene
            extra.append(pd.DataFrame({"symbol": [g], "ensg": [e], "uniprot": [None], "ensg2": [e], "syn": [[g]],
                                       "hpa": [e], "in_surfy": [False]}, index=[g]))
            print("control added outside the SURFY surface label:", g)
    genes = pd.concat([genes] + extra)
    genes = genes[~genes.index.duplicated()]
    genes.index.name = "sym"
    S = scp.reindex(genes["hpa"].values)
    S.index = genes.index
    B = tcp.reindex(genes["hpa"].values)
    B.index = genes.index
    out = genes[["hpa", "in_surfy"]].copy()
    out["syn"] = ["|".join(s) for s in genes["syn"]]
    out.to_csv(INTER / "surface_genes.tsv", sep="\t")
    S.columns = [str(c) for c in S.columns]
    B.columns = [str(c) for c in B.columns]
    S.to_parquet(INTER / "hpa_sc_surface.parquet")
    B.to_parquet(INTER / "hpa_tissue_surface.parquet")
    print("genes written:", len(out), "| SURFY:", int(out["in_surfy"].sum()))


if __name__ == "__main__":
    main()
