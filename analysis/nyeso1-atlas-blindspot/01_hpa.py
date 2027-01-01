"""Step 1: HPA release 26 single-cell and bulk values for the cancer-testis gene sets.

Writes
  results/hpa_genes.tsv          per gene: highest nCPM over testis germ-cell clusters and germ cell types, highest nCPM
                                 over all cell types, bulk testis TPM and nTPM (HPA samples; HPA's GTEx re-processing)
  results/hpa_testis_clusters.tsv  every testis cluster: cell type, cells, and read count and nCPM of four genes
  results/hpa_summary.tsv        summary values (quantity, value)
  results/hpa_methods_quote.tsv  the sentences of HPA's methods page on read alignment
"""
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ALL, DL, DUP, GERM_TYPES, RES, SINGLE, write_tsv  # noqa: E402

H = DL / "hpa"


def rd(name, usecols=None):
    z = zipfile.ZipFile(H / name)
    members = [m for m in z.namelist() if not m.endswith("/")]
    if len(members) != 1:
        raise ValueError(f"{name}: expected one member, got {members}")
    return pd.read_csv(z.open(members[0]), sep="\t", usecols=usecols)


def testis_clusters(genes):
    """Testis rows of the 24-million-row cluster table for the named genes, read line by line to keep memory small."""
    z = zipfile.ZipFile(H / "rna_single_cell_cluster.tsv.zip")
    member = [m for m in z.namelist() if not m.endswith("/")][0]
    want = set(genes)
    keep = []
    with z.open(member) as f:
        header = f.readline().decode().rstrip("\n").split("\t")
        if header != ["Gene", "Gene name", "Tissue", "Cluster", "Cell type", "Read count", "nCPM"]:
            raise ValueError(f"unexpected cluster table header {header}")
        for raw in f:
            p = raw.decode().rstrip("\n").split("\t")
            if p[2] == "testis" and p[1] in want:
                keep.append(p)
    out = pd.DataFrame(keep, columns=header)
    out["Read count"] = out["Read count"].astype(float)
    out["nCPM"] = out["nCPM"].astype(float)
    return out


cl = testis_clusters(ALL)
ct = rd("rna_single_cell_type.tsv.zip")
th = rd("rna_tissue_hpa.tsv.zip")
tg = rd("rna_tissue_gtex.tsv.zip")
ds = rd("rna_single_cell_datasets.tsv.zip")

tes = cl[cl["Tissue"] == "testis"]
types = sorted(tes["Cell type"].unique())
missing_types = set(GERM_TYPES) - set(types)
if missing_types:
    raise ValueError(f"germ-cell types missing from HPA testis clusters: {missing_types}")
germ_cl = tes[tes["Cell type"].isin(GERM_TYPES)]
germ_ct = ct[ct["Cell type"].str.lower().isin(GERM_TYPES)]
if germ_ct["Cell type"].str.lower().nunique() != len(GERM_TYPES):
    raise ValueError("not every germ cell type found in rna_single_cell_type")

rows = []
for g in ALL:
    a = germ_cl[germ_cl["Gene name"] == g]
    b = germ_ct[germ_ct["Gene name"] == g]
    c = ct[ct["Gene name"] == g]
    h = th[(th["Gene name"] == g) & (th["Tissue"] == "testis")]
    x = tg[(tg["Gene name"] == g) & (tg["Tissue"] == "testis")]
    in_sc = len(a) > 0
    r = dict(gene=g, set="duplicate" if g in DUP else "single_copy", in_hpa_single_cell=int(in_sc))
    if in_sc:
        top = a.sort_values(["nCPM", "Cluster"], ascending=[False, True]).iloc[0]
        r.update(germ_cluster_max_nCPM=f"{a['nCPM'].max():.1f}", germ_cluster_max_type=top["Cell type"],
                 germ_type_max_nCPM=f"{b['nCPM'].max():.1f}", any_type_max_nCPM=f"{c['nCPM'].max():.1f}")
    if len(h):
        r.update(hpa_bulk_testis_TPM=f"{h['TPM'].iloc[0]:.1f}", hpa_bulk_testis_nTPM=f"{h['nTPM'].iloc[0]:.1f}")
    if len(x):
        r.update(hpa_gtex_testis_TPM=f"{x['TPM'].iloc[0]:.1f}", hpa_gtex_testis_nTPM=f"{x['nTPM'].iloc[0]:.1f}")
    rows.append(r)
write_tsv(RES / "hpa_genes.tsv", rows)

# testis clusters: cells per cluster are not in this table; keep read counts and nCPM of the four key genes
key = ["CTAG1A", "CTAG1B", "CTAG2", "MAGEA4"]
k = tes[tes["Gene name"].isin(key)]
crow = []
for (cluster, ctype), sub in sorted(k.groupby(["Cluster", "Cell type"]), key=lambda t: int(re.sub(r"\D", "", str(t[0][0])))):
    r = dict(cluster=cluster, cell_type=ctype, germ=int(ctype in GERM_TYPES))
    for g in key:
        s = sub[sub["Gene name"] == g]
        r[f"{g}_reads"] = int(s["Read count"].iloc[0])
        r[f"{g}_nCPM"] = f"{s['nCPM'].iloc[0]:.1f}"
    crow.append(r)
write_tsv(RES / "hpa_testis_clusters.tsv", crow)

# summary
gdf = pd.DataFrame(rows)
present = gdf[gdf.in_hpa_single_cell == 1].copy()
present["v"] = present["germ_cluster_max_nCPM"].astype(float)
d = present[present.set == "duplicate"]
s = present[present.set == "single_copy"]
dsr = ds[ds["Tissue"] == "testis"].iloc[0]
cr = pd.DataFrame(crow)
germ_rows = cr[cr.germ == 1]
summ = {
    "testis_dataset_source": dsr["Data source"], "testis_dataset_cells": int(dsr["Cell count"]),
    "testis_dataset_reads": int(dsr["Total read count"]), "testis_dataset_pubmed": int(dsr["pubmed_id"]),
    "testis_clusters": int(cr.shape[0]), "testis_germ_clusters": int(germ_rows.shape[0]),
    "germ_reads_CTAG1A": int(germ_rows["CTAG1A_reads"].sum()), "germ_reads_CTAG1B": int(germ_rows["CTAG1B_reads"].sum()),
    "germ_reads_CTAG2": int(germ_rows["CTAG2_reads"].sum()), "germ_reads_MAGEA4": int(germ_rows["MAGEA4_reads"].sum()),
    "dup_genes_listed": len(DUP), "dup_genes_in_hpa": int(d.shape[0]), "single_genes_in_hpa": int(s.shape[0]),
    "dup_median_germ_max": round(float(d["v"].median()), 2), "single_median_germ_max": round(float(s["v"].median()), 2),
    "dup_frac_below_1": round(float((d["v"] < 1).mean()), 4), "dup_missing": ";".join(gdf[gdf.in_hpa_single_cell == 0].gene),
}
for g in key:
    rr = gdf[gdf.gene == g].iloc[0]
    for col in ("germ_cluster_max_nCPM", "germ_type_max_nCPM", "any_type_max_nCPM", "hpa_bulk_testis_TPM",
                "hpa_bulk_testis_nTPM", "hpa_gtex_testis_TPM", "hpa_gtex_testis_nTPM"):
        summ[f"{g}_{col}"] = rr[col]
    summ[f"{g}_germ_cluster_max_type"] = rr["germ_cluster_max_type"]
write_tsv(RES / "hpa_summary.tsv", [dict(quantity=q, value=v) for q, v in summ.items()])

# HPA's description of the alignment step (methods page as downloaded by fetch_data.sh)
html = (DL / "docs" / "hpa_single_cell_type_method_transcriptomics.html").read_text(errors="replace")
txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"<script.*?</script>|<style.*?</style>", " ", html, flags=re.S)))
quotes = []
for pat in [r"For RNA quantification, the FASTQ files were mapped[^.]*\.", r"FASTQ files were aligned using STAR[^.]*\.[^.]*\.[^.]*\.",
            r"For datasets sourced from the GEO repository \([^)]*\), we extracted FASTQ files[^.]*\."]:
    m = re.search(pat, txt)
    if not m:
        raise ValueError(f"HPA methods page: passage not found: {pat}")
    quotes.append(dict(pattern=pat, passage=m.group(0)))
if "soloMultiMappers" in txt:
    raise ValueError("HPA methods page now mentions soloMultiMappers; re-read it before using the unique-read statement")
write_tsv(RES / "hpa_methods_quote.tsv", quotes)
print(pd.DataFrame(rows).to_string(index=False))
print(summ)
