"""Human reference values: Human Protein Atlas single-cell types (nCPM) and GTEx v8 liver median TPM.

ALK2 share = ACVR1 / (ACVR1 + BMPR1A) for hepatocytes and the other liver cell types in the HPA single-cell type table,
and for GTEx liver (median TPM over samples). BMPR1B is reported alongside (it is barely expressed in liver). The HPA
table pools endothelial cells across organs, so the vascular and lymphatic endothelial rows are written separately.
From the HPA gene entries (XML), the annotated immunostaining level of ACVR1 and BMPR1A in liver hepatocytes.
Writes results/hpa_liver_cells.tsv, results/hpa_endothelial.tsv, results/hpa_liver_ihc.tsv, and
results/gtex_liver.tsv.
"""
import gzip
import io
import xml.etree.ElementTree as ET
import zipfile

import pandas as pd

from common import D, RES, share

GENES = ["ACVR1", "BMPR1A", "BMPR1B", "PRKAB1", "PRKAB2"]
CELLS = ["hepatocytes", "cholangiocytes", "hepatic stellate cells", "kupffer cells"]
ENDO = ["vascular endothelial cells", "lymphatic endothelial cells"]
with zipfile.ZipFile(D / "hpa" / "rna_single_cell_type.tsv.zip") as z:
    h0 = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
e = h0[h0["Gene name"].isin(GENES) & h0["Cell type"].isin(ENDO)]
e = e.pivot_table(index="Cell type", columns="Gene name", values="nCPM", aggfunc="first").reindex(ENDO)
if e[["ACVR1", "BMPR1A"]].isna().any().any():
    raise SystemExit("HPA endothelial rows missing for ACVR1 or BMPR1A")
e["alk2_share"] = [share(a, b) for a, b in zip(e["ACVR1"], e["BMPR1A"])]
e.reset_index().to_csv(RES / "hpa_endothelial.tsv", sep="\t", index=False, float_format="%.6g")
print(e.round(3).to_string())

# Annotated immunostaining level in liver hepatocytes (gene-level tissue IHC annotation of each HPA entry)
ihc = []
for gene, ens in (("ACVR1", "ENSG00000115170"), ("BMPR1A", "ENSG00000107779")):
    entry = ET.parse(D / "hpa" / f"{ens}_{gene}.xml").getroot().find("entry")
    if entry.findtext("name") != gene:
        raise SystemExit(f"HPA entry {ens} is not {gene}")
    te = [x for x in entry.findall("tissueExpression") if x.get("technology") == "IHC" and x.get("assayType") == "tissue"]
    if len(te) != 1:
        raise SystemExit(f"expected one gene-level IHC tissue annotation for {gene}, found {len(te)}")
    found = 0
    for d in te[0].iter("data"):
        if (d.findtext("tissue") or "").strip() != "Liver":
            continue
        for tc in d.iter("tissueCell"):
            if tc.findtext("cellType") == "Hepatocytes":
                lv = [x.text for x in tc.findall("level") if x.get("type") == "expression"]
                ihc.append(dict(gene=gene, ensembl=ens, tissue="Liver", cell_type="Hepatocytes", level=lv[0],
                                antibodies=";".join(sorted(a.get("id") for a in entry.findall("antibody")))))
                found += 1
    if found != 1:
        raise SystemExit(f"no unique liver hepatocyte IHC level for {gene}")
I = pd.DataFrame(ihc)
I.to_csv(RES / "hpa_liver_ihc.tsv", sep="\t", index=False)
print(I.to_string(index=False))

h = h0[h0["Gene name"].isin(GENES) & h0["Cell type"].isin(CELLS)]
w = h.pivot_table(index="Cell type", columns="Gene name", values="nCPM", aggfunc="first").reindex(CELLS)
w["alk2_share"] = [share(a, b) for a, b in zip(w["ACVR1"], w["BMPR1A"])]
w["prkab1_share"] = [share(a, b) for a, b in zip(w["PRKAB1"], w["PRKAB2"])]
w.reset_index().to_csv(RES / "hpa_liver_cells.tsv", sep="\t", index=False, float_format="%.6g")
print(w.round(3).to_string())

raw = open(D / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz", "rb").read()
txt = gzip.decompress(raw).decode() if raw[:2] == b"\x1f\x8b" else raw.decode()
g = pd.read_csv(io.StringIO(txt), sep="\t", skiprows=2)
g = g[g["Description"].isin(GENES)].set_index("Description")
liver = g["Liver"]
out = pd.DataFrame([dict(tissue="Liver", **{k: float(liver[k]) for k in GENES},
                         alk2_share=share(liver["ACVR1"], liver["BMPR1A"]),
                         prkab1_share=share(liver["PRKAB1"], liver["PRKAB2"]))])
out.to_csv(RES / "gtex_liver.tsv", sep="\t", index=False, float_format="%.6g")
print(out.round(3).to_string(index=False))
