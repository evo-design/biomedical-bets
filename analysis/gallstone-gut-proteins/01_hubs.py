"""Genome-wide scan for loci that move several proteins of the plasma intestinal epithelial module.

Input: GWAS Catalog bulk associations, release of 8 December 2026. Rule: associations with P < 5e-8 whose reported
trait names one of six module proteins (EPCAM, GPA33, SLC51B, S100A14, CXADR, TSPAN8) and is a level, protein,
abundance, or concentration trait, excluding ratios of two proteins and CXADR-like membrane protein (CLMP);
positions binned into 1-Mb windows (chromosome, floor(position / 1e6)); a hub is a window holding significant
associations for at least 3 of the 6 proteins. Multi-variant rows without a single position are dropped. Streams
the 756 MB table, keeping only matching rows.

Outputs: results/hub_assoc.tsv (matching associations), results/hubs.tsv (windows with >= 3 proteins).
"""
import csv
import io
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, write_tsv  # noqa: E402

ZIP = DL / "gwascat_release" / "gwas-catalog-associations_ontology-annotated-full.zip"
PROT = {"EPCAM": r"\bEPCAM\b|epithelial cell adhesion molecule", "GPA33": r"\bGPA33\b|glycoprotein A33",
        "SLC51B": r"\bSLC51B\b|organic solute transporter subunit beta", "S100A14": r"\bS100A14\b",
        "CXADR": r"\bCXADR\b(?!-like)|coxsackievirus and adenovirus receptor", "TSPAN8": r"\bTSPAN8\b|tetraspanin-8"}
RX = {k: re.compile(v, re.I) for k, v in PROT.items()}
ANY = re.compile("|".join(PROT.values()), re.I)
LEV = re.compile(r"level|protein|abundance|concentration", re.I)
RATIO = re.compile(r"\bratio\b", re.I)  # protein-to-protein ratio traits, e.g. "EPCAM/GPA33 protein level ratio"
KEEP = ["CHR_ID", "CHR_POS", "SNPS", "MAPPED_GENE", "P-VALUE", "DISEASE/TRAIT", "FIRST AUTHOR", "PUBMEDID",
        "STUDY ACCESSION", "STRONGEST SNP-RISK ALLELE", "OR or BETA", "95% CI (TEXT)"]

csv.field_size_limit(10 ** 8)
rows, n = [], 0
with zipfile.ZipFile(ZIP) as z:
    names = [x for x in z.namelist() if x.endswith(".tsv")]
    if len(names) != 1:
        raise RuntimeError(f"expected one table in {ZIP}, found {names}")
    with z.open(names[0]) as fh:
        rd = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline=""), delimiter="\t")
        head = next(rd)
        idx = {k: head.index(k) for k in KEEP}
        it = idx["DISEASE/TRAIT"]
        for r in rd:
            n += 1
            t = r[it]
            if not (ANY.search(t) and LEV.search(t)) or RATIO.search(t):
                continue
            for prot, rx in RX.items():
                if rx.search(t):
                    rows.append({**{k: r[i] for k, i in idx.items()}, "protein": prot})
print(f"read {n} association rows; {len(rows)} protein-trait matches")
if n < 1_000_000:
    raise RuntimeError(f"only {n} rows read from the GWAS Catalog table")

d = pd.DataFrame(rows)
d["P"] = pd.to_numeric(d["P-VALUE"], errors="coerce")
d["pos"] = pd.to_numeric(d["CHR_POS"], errors="coerce")
d = d[(d.P < 5e-8) & d.pos.notna()].copy()
d["pos"] = d.pos.astype(int)
d["bin"] = d.CHR_ID.astype(str) + ":" + (d.pos // 1_000_000).astype(str) + "Mb"
d = d.sort_values(["protein", "CHR_ID", "pos", "P", "STUDY ACCESSION", "SNPS"]).reset_index(drop=True)
write_tsv(d.drop(columns=["P-VALUE", "CHR_POS"]), "hub_assoc.tsv")

hubs = []
for b, g in d.groupby("bin"):
    prots = sorted(set(g.protein))
    if len(prots) < 3:
        continue
    top = g.sort_values(["P", "SNPS"]).iloc[0]
    hubs.append({"bin": b, "chrom": g.CHR_ID.iloc[0], "n_prot": len(prots), "proteins": ",".join(prots),
                 "n_assoc": len(g), "min_p": top.P, "top_snp": top.SNPS, "top_protein": top.protein,
                 "top_trait": top["DISEASE/TRAIT"], "top_beta": top["OR or BETA"], "top_ci": top["95% CI (TEXT)"],
                 "top_allele": top["STRONGEST SNP-RISK ALLELE"], "top_author": top["FIRST AUTHOR"],
                 "mapped_genes": ";".join(sorted(set(map(str, g.MAPPED_GENE))))})
H = pd.DataFrame(hubs)
H["min_p_sort"] = H.min_p.clip(lower=1e-320)
H = H.sort_values(["n_prot", "min_p_sort", "bin"], ascending=[False, True, True]).drop(columns="min_p_sort")
write_tsv(H, "hubs.tsv")
print(H[["bin", "n_prot", "proteins", "min_p", "top_snp", "mapped_genes"]].to_string())
