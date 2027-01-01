"""Define the hub proteins, the Olink panel, and the summary-statistics reads from the GWAS Catalog extract.

Inputs: results/studies.tsv and results/associations.tsv (catalog.py).
Outputs:
  results/hub_rows.tsv          curated UK Biobank Olink rows at rs56278466 (one per protein, signed effect of G)
  results/window_rows.tsv       curated UK Biobank Olink rows placed by the catalog within 250 kb of rs56278466
  results/unplaced_rows.tsv     curated UK Biobank Olink rows without a catalog position (02_analysis.py places those
                                whose rsID appears in the MRC1-region summary statistics)
  results/interval_rows.tsv     curated INTERVAL SomaScan rows at rs56278466
  results/panel.tsv             every UK Biobank Olink protein study (2,923) with its protein name
  results/requests.tsv          windows to read (fetch_data.sh rows): the MRC1 region (250 kb each side) in the MRC1,
                                BCAN, and CNTN2 files, and rs56278466 in the CLEC4G file and in the files of five UK
                                Biobank blood measures analyzed in the same study (AST, GGT, albumin, monocyte and
                                neutrophil counts)
"""
import sys
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"
RS, CHR, POS = "rs56278466", "10", 17833858      # MRC1 intron, GRCh38
W = 250000

st = pd.read_csv(RES / "studies.tsv", sep="\t", dtype=str)
asc = pd.read_csv(RES / "associations.tsv", sep="\t", dtype=str)

panel = st[st.trait.str.endswith(" protein levels")].copy()
panel["protein"] = panel.trait.str.replace(" protein levels", "", regex=False)
panel = panel.sort_values("accession")[["accession", "protein", "folder"]]
panel.to_csv(RES / "panel.tsv", sep="\t", index=False)
print(f"Olink protein studies: {len(panel)}")

loya = asc[(asc.PUBMEDID == "39789286") & asc["DISEASE/TRAIT"].str.endswith(" protein levels")].copy()
loya["protein"] = loya["DISEASE/TRAIT"].str.replace(" protein levels", "", regex=False)
ci = loya["95% CI (TEXT)"].fillna("")
if not (ci.str.contains("increase") | ci.str.contains("decrease")).all():
    sys.exit("curated rows without a stated direction (increase or decrease)")
loya["sign"] = ci.str.contains("decrease").map({True: -1, False: 1})
loya["beta"] = pd.to_numeric(loya["OR or BETA"], errors="coerce") * loya["sign"]
loya["p"] = pd.to_numeric(loya["P-VALUE"], errors="coerce")
loya["risk_allele"] = loya["STRONGEST SNP-RISK ALLELE"].str.split("-").str[-1]
cols = ["protein", "STUDY ACCESSION", "SNPS", "CHR_ID", "CHR_POS", "risk_allele", "RISK ALLELE FREQUENCY", "beta", "p"]

hub = loya[loya.SNPS == RS].copy()
bad = hub[hub.risk_allele != "G"]
if len(bad):
    sys.exit(f"curated rows at {RS} with a risk allele other than G: {bad.protein.tolist()}")
hub = hub.sort_values(["p", "protein"]).drop_duplicates("protein")[cols]
hub.to_csv(RES / "hub_rows.tsv", sep="\t", index=False)
print(f"proteins with a curated association at {RS}: {len(hub)} ({(hub.beta > 0).sum()} raised by G)")

pos = pd.to_numeric(loya.CHR_POS, errors="coerce")
win = loya[(loya.CHR_ID == CHR) & ((pos - POS).abs() <= W)].copy()
win = win.sort_values(["SNPS", "protein"])[cols]
win.to_csv(RES / "window_rows.tsv", sep="\t", index=False)
print(f"proteins with a curated association placed within 250 kb: {win.protein.nunique()}; variants: {win.SNPS.nunique()}")
unp = loya[pos.isna()].sort_values(["SNPS", "protein"])[cols]
unp.to_csv(RES / "unplaced_rows.tsv", sep="\t", index=False)
print(f"curated rows without a catalog position: {len(unp)}")

iv = asc[(asc.PUBMEDID == "29875488") & (asc.SNPS == RS)].sort_values("DISEASE/TRAIT")
iv.to_csv(RES / "interval_rows.tsv", sep="\t", index=False)
print(f"INTERVAL SomaScan rows at {RS}: {len(iv)}")

BLOOD = {"Aspartate aminotransferase levels (UKB data field 30650)": "AST",
         "Gamma glutamyltransferase levels (UKB data field 30730)": "GGT",
         "Albumin levels (UKB data field 30600)": "albumin",
         "Monocyte count (UKB data field 30130)": "monocytes",
         "Neutrophill count (UKB data field 30140)": "neutrophils"}
reg = panel[panel.protein.isin(["MRC1", "BCAN", "CNTN2"])][["accession", "protein", "folder"]].copy()
if len(reg) != 3:
    sys.exit("expected one study each for MRC1, BCAN, and CNTN2")
reg["chrom"], reg["start"], reg["end"] = CHR, POS - W, POS + W
bl = st[st.trait.isin(BLOOD)][["accession", "trait", "folder"]].copy()
if len(bl) != len(BLOOD):
    sys.exit("blood measure studies missing")
bl["protein"] = bl.trait.map(BLOOD)
bl["chrom"], bl["start"], bl["end"] = CHR, POS, POS
cl = panel[panel.protein == "CLEC4G"][["accession", "protein", "folder"]].copy()
cl["chrom"], cl["start"], cl["end"] = CHR, POS, POS
rq = pd.concat([reg, cl, bl[["accession", "protein", "folder", "chrom", "start", "end"]]]).sort_values("accession")
rq.to_csv(RES / "requests.tsv", sep="\t", index=False)
print(rq[["accession", "protein", "start", "end"]].to_string(index=False))
