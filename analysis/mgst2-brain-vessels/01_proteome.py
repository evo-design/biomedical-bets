"""Protein and laser-capture RNA in brain microvessels of human, cynomolgus monkey, and mouse.

Inputs (fetch_data.sh): the microvessel proteome workbook of Kumabe et al. 2025 (sheets S2 human, S3 mouse, S4 monkey,
S5 ortholog table; values are fractions of total sample intensity, reported here as parts per million), the
laser-capture microvessel RNA-seq workbook of Song et al. 2020 (TPM), the human blood-brain barrier microvessel
proteome of a 2025 lifespan study (34 samples), the peptide identifications of the aged mouse brain microvessel
proteome PXD038483, the human and mouse brain tissue proteomes of Pokhilko et al. 2021, and the Human Protein Atlas
normal tissue staining table.

    python3 analysis/mgst2-brain-vessels/01_proteome.py
"""
import collections
import gzip
import re
import warnings
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import openpyxl
import pandas as pd

from common import GENES, IN, log, write

warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")
SUPP = IN / "supp"


def sheet(wb, name, hdr_row):
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [str(h) if h is not None else f"c{i}" for i, h in enumerate(rows[hdr_row])]
    return pd.DataFrame(rows[hdr_row + 1:], columns=hdr)


# ---- 1. Species sheets S2-S4: per-gene values in each sample group ----
wb = openpyxl.load_workbook(SUPP / "12987_2025_650_MOESM2_ESM.xlsx", read_only=True, data_only=True)
S2, S3, S4 = sheet(wb, "S2", 2), sheet(wb, "S3", 2), sheet(wb, "S4", 2)
for nm, df in [("S2", S2), ("S3", S3), ("S4", S4)]:
    sums = df.iloc[:, 3:].apply(pd.to_numeric, errors="coerce").sum()
    log(nm, df.shape, "column sums (should be 1):", sums.round(3).min(), sums.round(3).max())

groups = {
    "human": (S2, {"BMV": [f"BMVs_{i}" for i in (1, 2, 3)], "brain": [f"Brain_{i}" for i in (1, 2, 3)],
                   "prBME": [f"prBME_{i}" for i in (1, 2, 3)], "hCMEC_D3": [f"hCMEC/D3_{i}" for i in (1, 2, 3)],
                   "HBMEC_cib": [f"HBMEC/cib_{i}" for i in (1, 2, 3)], "HUVEC": [f"HUVEC_{i}" for i in (1, 2, 3)]}),
    "mouse": (S3, {"BMV": [f"BMVs_{i}" for i in (1, 2, 3)], "brain": [f"Brain_{i}" for i in (1, 2, 3)],
                   "MBEC4": [f"MBEC4_{i}" for i in (1, 2, 3)]}),
    "monkey": (S4, {"BMV": [f"BMVs_{i}" for i in range(1, 6)], "brain": [f"Brain_{i}" for i in range(1, 6)]}),
}
rows = []
for species, (df, cg) in groups.items():
    sym = df["Gene"].astype(str).str.upper()
    for g in GENES:
        sub = df[sym == g]
        for grp, cols in cg.items():
            if len(sub):
                v = sub[cols].apply(pd.to_numeric, errors="coerce").fillna(0).sum(0).values * 1e6  # sum isoform rows
            else:
                v = np.zeros(len(cols))
            rows.append(dict(species=species, gene=g, group=grp, in_table=bool(len(sub)), n=len(cols),
                             detected=int((v > 0).sum()), median_ppm=float(np.median(v)),
                             values_ppm=";".join(f"{x:.2f}" for x in v)))
write(pd.DataFrame(rows), "proteome_genes.tsv")

# ---- 2. Ortholog table S5: how often a human-detected vessel protein is absent from mouse vessels ----
rows5 = list(wb["S5"].iter_rows(values_only=True))
S5 = pd.DataFrame(rows5[4:], columns=[f"c{i}" for i in range(len(rows5[3]))])
S5["H"] = S5["c0"].astype(str).str.upper()
num = lambda cols: S5[[f"c{i}" for i in cols]].apply(pd.to_numeric, errors="coerce").fillna(0) * 1e6  # noqa: E731
h, m, k = num(range(15, 18)), num(range(24, 27)), num(range(33, 38))  # vessel columns: human, mouse, monkey
S5["det_h"], S5["det_m"], S5["det_k"] = (h > 0).sum(1).values, (m > 0).sum(1).values, (k > 0).sum(1).values
S5["med_h"], S5["med_m"], S5["med_k"] = h.median(axis=1).values, m.median(axis=1).values, k.median(axis=1).values
S5u = S5[~S5.H.duplicated(keep=False)]  # rows with a unique human symbol
h3 = S5u[S5u.det_h == 3]
pat = h3[h3.det_m == 0].sort_values(["med_h", "H"], ascending=[False, True])
bg = []
for g in GENES:
    r = S5u[S5u.H == g]
    if not len(r):
        continue
    r = r.iloc[0]
    bg.append(dict(gene=g, det_h=int(r.det_h), det_m=int(r.det_m), det_k=int(r.det_k), med_h=float(r.med_h),
                   n_unique_rows=len(S5u), n_human3=len(h3), n_human3_mouse0=len(pat),
                   frac_human3_mouse0=len(pat) / len(h3),
                   n_human3_mouse0_at_least_as_abundant=int((pat.med_h >= r.med_h).sum()) if r.det_m == 0 else np.nan))
write(pd.DataFrame(bg), "proteome_background.tsv")
write(pat[["H", "med_h", "det_k", "med_k"]].head(40).rename(columns={"H": "gene"}), "proteome_top_human_only.tsv")

# ---- 3. Laser-capture microvessel RNA (TPM) ----
wb2 = openpyxl.load_workbook(SUPP / "41598_2020_69096_MOESM2_ESM.xlsx", read_only=True, data_only=True)
lrows = []
for species, sh in [("human", "Human-TPM"), ("mouse", "Mouse-TPM")]:
    rr = list(wb2[sh].iter_rows(values_only=True))
    df = pd.DataFrame(rr[1:], columns=["gene", "v1", "v2", "v3", "wb1", "wb2", "wb3"])
    df["G"] = df.gene.astype(str).str.upper()
    for g in GENES:
        sub = df[df.G == g]
        if not len(sub):
            lrows.append(dict(species=species, gene=g, in_table=False))
            continue
        v = sub[["v1", "v2", "v3"]].astype(float).values[0]
        w = sub[["wb1", "wb2", "wb3"]].astype(float).values[0]
        lrows.append(dict(species=species, gene=g, in_table=True, vessel_median_tpm=float(np.median(v)),
                          vessel_detected=int((v > 0).sum()), vessel_values=";".join(f"{x:.2f}" for x in v),
                          brain_median_tpm=float(np.median(w)), brain_values=";".join(f"{x:.2f}" for x in w)))
write(pd.DataFrame(lrows), "lcm_rna.tsv")

# ---- 4. Human blood-brain barrier microvessel proteome (34 samples, fetal to elderly) ----
wb3 = openpyxl.load_workbook(SUPP / "41598_2025_31224_MOESM3_ESM.xlsx", read_only=True, data_only=True)
rr = list(wb3["Protein_list_with_correlation"].iter_rows(values_only=True))
hdr = [str(x).strip() if x is not None else "" for x in rr[0]]
samp = [r for r in rr[1:] if r[0] and re.match(r"(Fetus|Adult)", str(r[0]))]
mat = pd.DataFrame([list(r[2:]) for r in samp], columns=hdr[2:], index=[r[0] for r in samp])
mat = mat.drop(columns=["type"])  # last column is a row label ("Sample"), not a protein; 6,223 proteins remain
mat = mat.apply(pd.to_numeric, errors="coerce").fillna(0)
log("human BBB proteome", mat.shape)
brows = []
for g in GENES:
    cols = [c for c in mat.columns if c == g or c.startswith(g + ".")]
    if not cols:
        brows.append(dict(gene=g, in_table=False, n_samples=len(mat), n_proteins=mat.shape[1]))
        continue
    v = mat[cols].sum(1)
    brows.append(dict(gene=g, in_table=True, n_samples=len(mat), n_proteins=mat.shape[1], detected=int((v > 0).sum()),
                      median=float(v.median())))
write(pd.DataFrame(brows), "human_bbb_proteome.tsv")

# ---- 5. Aged mouse brain microvessel proteome PXD038483: peptide-spectrum matches per gene ----
MOUSE = ["Mgst2", "Mgst1", "Mgst3", "Ltc4s", "Alox5", "Alox5ap", "Cldn5", "Pecam1", "Cdh5", "Pdgfrb", "Acta2"]
dbseq, pe2db = {}, {}
gene_pep, gene_psm = collections.defaultdict(set), collections.Counter()
for _, el in ET.iterparse(gzip.open(IN / "pride" / "PXD038483.mzid.gz"), events=("end",)):
    tag = el.tag.split("}")[-1]
    if tag == "DBSequence":
        desc = ""
        for c in el:
            if c.tag.endswith("cvParam") and "description" in (c.get("name") or ""):
                desc = c.get("value") or ""
        mm = re.search(r"GN=(\S+)", desc)
        dbseq[el.get("id")] = mm.group(1) if mm else "ACC:" + (el.get("accession") or "")
        el.clear()
    elif tag == "PeptideEvidence":
        pe2db[el.get("id")] = (el.get("dBSequence_ref"), el.get("peptide_ref"))
        el.clear()
    elif tag == "SpectrumIdentificationItem":
        if el.get("passThreshold") in ("true", None):
            genes = set()
            for c in el:
                if c.tag.endswith("PeptideEvidenceRef"):
                    db, pep = pe2db.get(c.get("peptideEvidence_ref"), (None, None))
                    if db is not None:
                        gg = dbseq.get(db, "?")
                        genes.add(gg)
                        gene_pep[gg].add(pep)
            for gg in genes:
                gene_psm[gg] += 1
        el.clear()
    elif tag in ("SpectrumIdentificationResult", "Peptide"):
        el.clear()
allg = set(dbseq.values())
prows = [dict(gene=g, in_database=g in allg, n_peptides=len(gene_pep.get(g, ())), n_psm=gene_psm.get(g, 0),
              n_database_entries=len(dbseq), n_genes_with_psm=len(gene_psm)) for g in MOUSE]
write(pd.DataFrame(prows), "mouse_pxd038483.tsv")

# ---- 6. Human and mouse brain tissue proteomes (Pokhilko et al. 2021, supplementary file 2) ----
wb4 = openpyxl.load_workbook(SUPP / "sj-xlsx-2-jcb-10.1177_0271678X211004307.xlsx", read_only=True, data_only=True)
jrows = []
for ws in wb4.worksheets:
    rr = list(ws.iter_rows(values_only=True))
    if len(rr) < 5:
        continue
    body = [x for x in rr[1:] if x[1]]
    syms = [str(x[1]).upper() for x in body]
    for g in GENES:
        hit = [x for x in body if str(x[1]).upper() == g]
        vals = [float(v or 0) for v in hit[0][4:7]] if hit else []  # the sheet's own fraction, 3 replicates
        jrows.append(dict(sheet=ws.title, n_proteins=len(syms), gene=g, listed=bool(hit),
                          unique_peptides=int(hit[0][3]) if hit else 0, replicates_detected=sum(v > 0 for v in vals)))
write(pd.DataFrame(jrows), "brain_tissue_proteomes.tsv")

# ---- 7. Human Protein Atlas normal tissue staining ----
with zipfile.ZipFile(IN / "hpa" / "normal_ihc_data.tsv.zip") as z:
    with z.open(z.namelist()[0]) as fh:
        ihc = pd.read_csv(fh, sep="\t", dtype=str)
log("HPA staining table", ihc.shape, list(ihc.columns))
sub = ihc[ihc["Gene name"].isin(GENES)].sort_values(["Gene name", "Tissue", "Cell type"])
write(sub, "hpa_staining.tsv")
