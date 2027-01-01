"""Step 2: the list of genes that encode cell-surface proteins (the "surface universe").

A reviewed human UniProt entry counts as surface if the SURFY in silico surfaceome (Bausch-Fluck et al. 2018) labels it
"surface", or if UniProt places it at the cell membrane or cell surface and it has an annotated extracellular
topological domain, a GPI anchor, or a transmembrane segment together with a signal peptide. For each entry we also
record the length of its annotated extracellular topological domains (used to flag proteins with almost no ectodomain).

Output: results/surface_universe.tsv (one row per UniProt entry, with the surface flag) and results/surface_genes.tsv.
"""
import re

import pandas as pd

from common import DL, RES, write_tsv

u = pd.read_csv(DL / "uniprot" / "uniprot_human_sp.tsv.gz", sep="\t", dtype=str)
u = u.rename(columns={"Entry": "acc", "Gene Names (primary)": "gene", "Gene Names": "gene_names",
                      "Subcellular location [CC]": "loc", "Topological domain": "topo", "Transmembrane": "tm",
                      "Lipidation": "lipid", "Signal peptide": "signal"})
release = (DL / "uniprot" / "uniprot_release.txt").read_text().strip()
print("UniProt release", release, "entries", len(u))

sx = pd.read_excel(DL / "surfy" / "table_S3_surfaceome.xlsx", sheet_name="SurfaceomeMasterTable", header=1)
acc_col = [c for c in sx.columns if str(c).strip().lower() in ("uniprot accession", "accession", "uniprot")]
lab_col = [c for c in sx.columns if str(c).strip().lower() == "surfaceome label"]
if len(acc_col) != 1 or len(lab_col) != 1:
    raise SystemExit(f"cannot identify SURFY accession/label columns: {sx.columns.tolist()}")
lab = sx[lab_col[0]].astype(str).str.strip().str.lower()
surfy = set(sx.loc[lab == "surface", acc_col[0]].astype(str))
print("SURFY surface accessions", len(surfy))

SPAN = re.compile(r"(TOPO_DOM|TRANSMEM) (\?|<?\d+)\.\.(\?|>?\d+); /note=\"([^\"]*)\"")


def spans(s, kind):
    out = []
    if not isinstance(s, str):
        return out
    for m in SPAN.finditer(s):
        if m.group(1) != kind:
            continue
        a, b = m.group(2).lstrip("<"), m.group(3).lstrip(">")
        if a.isdigit() and b.isdigit():
            out.append((int(a), int(b), m.group(4)))
    return out


MEMBRANE = re.compile(r"Cell membrane|Cell surface|Apical cell membrane|Basolateral cell membrane|Basal cell membrane|"
                      r"Lateral cell membrane")
rows = []
for d in u[["acc", "gene", "gene_names", "loc", "topo", "tm", "lipid", "signal"]].to_dict("records"):
    topo = spans(d["topo"], "TOPO_DOM")
    tm = spans(d["tm"], "TRANSMEM")
    ecd = sum(b - a + 1 for a, b, n in topo if n.lower().startswith("extracellular"))
    gpi = "GPI-anchor" in str(d["lipid"])
    sig = isinstance(d["signal"], str)
    cell_mem = bool(MEMBRANE.search(str(d["loc"])))
    up_surface = cell_mem and (ecd > 0 or gpi or (len(tm) > 0 and sig))
    rows.append(dict(acc=d["acc"], gene=d["gene"], gene_names=d["gene_names"], n_tm=len(tm), ecd_len=ecd, gpi=gpi,
                     cell_membrane_loc=cell_mem, surfy=d["acc"] in surfy, uniprot_surface=up_surface,
                     surface=(d["acc"] in surfy) or up_surface))
t = pd.DataFrame(rows).sort_values("acc")
write_tsv(t, RES / "surface_universe.tsv")
s = t[t.surface & t.gene.notna()]
genes = s.groupby("gene", as_index=False).agg(acc=("acc", "first"), ecd_len=("ecd_len", "max"), n_entries=("acc", "size"))
write_tsv(genes.sort_values("gene"), RES / "surface_genes.tsv")
print("surface entries", int(t.surface.sum()), "surface genes", len(genes), "SURFY", int(t.surfy.sum()),
      "UniProt rule", int(t.uniprot_surface.sum()))
for g in ["ACVR1C", "TRARG1", "AQP7", "SLC7A10", "ADRB3", "CD36", "SLC2A4", "PTPRC", "ASGR1"]:
    x = t[t.gene == g]
    print(g, x[["acc", "surface", "surfy", "uniprot_surface", "ecd_len"]].to_dict("records"))
