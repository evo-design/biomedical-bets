"""Define the proteins, variants, and summary-statistics windows of the analysis from the GWAS Catalog extract.

Inputs: results/studies.tsv and results/associations.tsv (catalog.py).
Outputs:
  results/locus_proteins.tsv   proteins with a curated UK Biobank Olink association within 250 kb of R293X
  results/series_variants.tsv  R293X and every curated MSR1-region variant (chr8:16.05-16.34 Mb) of MSR1, C1QTNF5,
                               or LGALS3BP in the UK Biobank Olink study
  results/fenland_rows.tsv     curated Fenland SomaScan rows at R293X for C1QTNF5 and LGALS3BP
  results/requests.tsv         summary-statistics windows to read (fetch_data.sh rows)
"""
import sys
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"
R293X, POS = "rs41341748", 16155085          # MSR1 p.Arg293Ter, GRCh38 chr8:16,155,085
WIN = (16050000, 16340000)                     # MSR1 region read from every file
SOMA_CSF = {"C1QTNF5": ["Complement C1q tumor necrosis factor-related protein 5 levels"],
            "MSR1": ["Macrophage scavenger receptor types I and II:Cytoplasmic domain levels",
                     "Macrophage scavenger receptor types I and II:Extracellular domain (analyte X11282.16) levels",
                     "Macrophage scavenger receptor types I and II:Extracellular domain (analyte X15533.97) levels",
                     "Macrophage scavenger receptor types I and II:Extracellular domain (analyte X3684.78) levels"]}

st = pd.read_csv(RES / "studies.tsv", sep="\t", dtype=str)
asc = pd.read_csv(RES / "associations.tsv", sep="\t", dtype=str)
loya = asc[(asc.PUBMEDID == "39789286") & asc["DISEASE/TRAIT"].str.endswith(" protein levels")].copy()
loya["protein"] = loya["DISEASE/TRAIT"].str.replace(" protein levels", "", regex=False)
loya = loya[(loya.CHR_ID == "8") & loya.CHR_POS.str.fullmatch(r"\d+")].copy()
loya["pos"] = loya.CHR_POS.astype(int)

near = loya[(loya.pos - POS).abs() <= 250000]
prot = sorted(near.protein.unique())
if len(prot) == 0:
    sys.exit("no curated Olink associations near R293X")
lp = pd.DataFrame({"protein": prot})
lp.to_csv(RES / "locus_proteins.tsv", sep="\t", index=False)
print(f"locus proteins within 250 kb of {R293X}: {len(prot)}: {', '.join(prot)}")

ser = loya[loya.protein.isin(["MSR1", "C1QTNF5", "LGALS3BP"]) & loya.pos.between(*WIN)]
sv = (ser.groupby(["SNPS", "pos"]).protein.apply(lambda s: ";".join(sorted(set(s)))).reset_index()
      .rename(columns={"SNPS": "rsid", "protein": "curated_for"}))
if R293X not in set(sv.rsid):
    sv = pd.concat([sv, pd.DataFrame([{"rsid": R293X, "pos": POS, "curated_for": "-"}])])
sv = sv.sort_values("pos").reset_index(drop=True)
sv.to_csv(RES / "series_variants.tsv", sep="\t", index=False)
print(f"series variants: {len(sv)}")

fen = asc[(asc.PUBMEDID == "34648354") & (asc.SNPS == R293X)].copy()
fen = fen.sort_values(["DISEASE/TRAIT", "STUDY ACCESSION"])
fen.to_csv(RES / "fenland_rows.tsv", sep="\t", index=False)
print(f"Fenland rows at {R293X}: {len(fen)}")

req = []
for p in prot:
    for ds, trait in (("olink_plasma", f"{p} protein levels"), ("olink_csf", f"Cerebrospinal fluid protein {p} levels")):
        m = st[(st.dataset == ds) & (st.trait == trait)]
        if len(m) > 1:
            sys.exit(f"several {ds} studies for {p}")
        if len(m) == 1:
            req.append((p, ds, m.accession.iloc[0], m.folder.iloc[0]))
for p, traits in SOMA_CSF.items():
    for t in traits:
        m = st[(st.dataset == "soma_csf") & (st.trait == t)]
        if len(m) != 1:
            sys.exit(f"expected one SomaScan CSF study for {t}")
        req.append((p, "soma_csf", m.accession.iloc[0], m.folder.iloc[0]))
rq = pd.DataFrame(req, columns=["protein", "dataset", "accession", "folder"])
rq["chrom"], rq["start"], rq["end"] = "8", WIN[0], WIN[1]
rq = rq.sort_values(["dataset", "protein", "accession"]).reset_index(drop=True)
rq.to_csv(RES / "requests.tsv", sep="\t", index=False)
print(rq.groupby("dataset").size().to_string())
