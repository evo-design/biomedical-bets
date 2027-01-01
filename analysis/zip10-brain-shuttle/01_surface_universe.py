"""Cell-surface gene sets used to rank brain-endothelial transcripts.

Three independent definitions, each mapped to HGNC protein-coding symbols:
  surfy    SURFY in silico human surfaceome (Bausch-Fluck et al. 2018; 2,886 proteins labelled "surface").
  uniprot  UniProt Swiss-Prot human (release in fetch log): subcellular location "Cell membrane" and an extracellular
           segment, meaning an extracellular topological domain, a GPI anchor, or a signal peptide followed by a
           transmembrane helix (many multi-pass proteins, ZIP10 among them, carry no topology lines).
  hpa      Human Protein Atlas: "Plasma membrane" among the main or additional subcellular locations and the protein
           class "Predicted membrane proteins".
"union" is any of the three. Also writes the UniProt topology of ZIP10 and the positive controls.
"""
import re
import zipfile

import pandas as pd

from common import DL, RES, SHUTTLES, ZIP10, hgnc, symbol_map, write_tsv, write_json


def main():
    h = hgnc()
    smap = symbol_map(h)
    acc2sym = {}
    for s, ids in zip(h["symbol"], h["uniprot_ids"].fillna("")):
        for a in ids.strip('"').split("|"):
            if a:
                acc2sym.setdefault(a, s)

    surfy = pd.read_excel(DL / "surfy" / "table_S3_surfaceome.xlsx", sheet_name="in silico surfaceome only", header=1)
    surfy = surfy[surfy["Surfaceome Label"] == "surface"]
    s_sym = set(surfy["UniProt accession"].map(acc2sym).dropna()) | set(
        surfy["UniProt gene"].astype(str).map(smap).dropna())

    up = pd.read_csv(DL / "uniprot" / "uniprot_human_sp_membrane.tsv.gz", sep="\t", dtype=str).fillna("")
    loc = up["Subcellular location [CC]"].str.contains(r"\bCell membrane\b")
    extra = up["Topological domain"].str.contains("Extracellular")
    gpi = up["Lipidation"].str.contains("GPI-anchor")
    sp_tm = (up["Signal peptide"] != "") & (up["Transmembrane"] != "")
    up["is_surface"] = loc & (extra | gpi | sp_tm)
    up["symbol"] = up["Entry"].map(acc2sym).fillna(up["Gene Names (primary)"].map(smap))
    u_sym = set(up.loc[up["is_surface"], "symbol"].dropna())

    with zipfile.ZipFile(DL / "hpa" / "proteinatlas.tsv.zip") as z:
        name = [n for n in z.namelist() if n.endswith(".tsv")][0]
        hpa = pd.read_csv(z.open(name), sep="\t", dtype=str, low_memory=False).fillna("")
    pm = (hpa["Subcellular main location"].str.contains("Plasma membrane")
          | hpa["Subcellular additional location"].str.contains("Plasma membrane"))
    mem = hpa["Protein class"].str.contains("Predicted membrane proteins")
    ens = dict(zip(h["ensembl_gene_id"], h["symbol"]))
    hpa["symbol"] = hpa["Ensembl"].map(ens)
    h_sym = set(hpa.loc[pm & mem, "symbol"].dropna())

    allpc = sorted(set(h["symbol"]))
    u = pd.DataFrame({"symbol": allpc})
    u["ensembl"] = u["symbol"].map(dict(zip(h["symbol"], h["ensembl_gene_id"])))
    u["surfy"] = u["symbol"].isin(s_sym)
    u["uniprot"] = u["symbol"].isin(u_sym)
    u["hpa"] = u["symbol"].isin(h_sym)
    write_tsv(u, RES / "surface_universe.tsv", sort="symbol")

    # Topology of ZIP10 and the positive controls (UniProt features, as annotated).
    rows = []
    for g in [ZIP10] + SHUTTLES:
        r = up[up["symbol"] == g]
        r = r[r["Entry Name"].str.endswith("_HUMAN")].iloc[0]
        tms = [tuple(map(int, m)) for m in re.findall(r"TRANSMEM (\d+)\.\.(\d+)", r["Transmembrane"])]
        sig = re.findall(r"SIGNAL (\d+)\.\.(\d+)", r["Signal peptide"])
        glyc = re.findall(r"CARBOHYD (\d+)", r["Glycosylation"])
        rows.append({"symbol": g, "accession": r["Entry"], "length": int(r["Length"]),
                     "signal_end": int(sig[0][1]) if sig else 0, "n_tm": len(tms),
                     "first_tm_start": tms[0][0] if tms else 0,
                     "n_glyc_before_first_tm": sum(int(x) < (tms[0][0] if tms else 10**9) for x in glyc),
                     "surfy": g in s_sym, "uniprot": g in u_sym, "hpa": g in h_sym})
    topo = pd.DataFrame(rows)
    write_tsv(topo, RES / "topology.tsv")
    z = topo[topo["symbol"] == ZIP10].iloc[0]
    n = {"n_protein_coding": len(u), "n_surfy": int(u["surfy"].sum()), "n_uniprot": int(u["uniprot"].sum()),
         "n_hpa": int(u["hpa"].sum()), "n_union": int((u["surfy"] | u["uniprot"] | u["hpa"]).sum()),
         "n_all_three": int((u["surfy"] & u["uniprot"] & u["hpa"]).sum()),
         "zip10_in_sets": [k for k in ("surfy", "uniprot", "hpa") if bool(z[k])],
         "zip10_length": int(z["length"]), "zip10_signal_end": int(z["signal_end"]), "zip10_n_tm": int(z["n_tm"]),
         "zip10_first_tm_start": int(z["first_tm_start"]),
         "zip10_ectodomain_len": int(z["first_tm_start"] - z["signal_end"] - 1),
         "zip10_ecto_glyc_sites": int(z["n_glyc_before_first_tm"]),
         "uniprot_release": (DL / "uniprot" / "release.txt").read_text().strip()}
    write_json(n, RES / "n01_surface.json")
    print(n)


if __name__ == "__main__":
    main()
