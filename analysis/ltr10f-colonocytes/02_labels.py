"""Cell label tables for every library (step 02).

For each dataset, writes DATA/ltr10f-colonocytes/labels/<dataset>.tsv.gz with one row per labelled cell:
  library (fragment file name), barcode (as written in the fragment file), donor, sample, sample_class, group (cell type).
and labels/libraries.tsv (one row per library). Labels are the authors' own; nothing is re-clustered.

Becker et al. 2022 (GSE201336): epithelial, stromal and immune label files. Some GEO libraries share a sample name
(re-sequenced or re-processed captures with -R1/-R2 label suffixes). A library is matched to the label sample whose
barcodes are most often seen among the first 3 million fragments of the library; the match must cover at least half
of that sample's barcodes, and no label sample may be matched twice.
GSE273194: author metadata (Zenodo 21508422), control ascending-colon libraries.
GSE184462: GEO cell metadata, transverse and sigmoid colon libraries.
TCGA scATAC COAD: cells in the authors' cancer-only object on GDC (all malignant by construction).
"""
import gzip
import io
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "ltr10f-colonocytes" / "dl"
OUT = DATA / "ltr10f-colonocytes" / "labels"
OUT.mkdir(parents=True, exist_ok=True)
HERE = Path(__file__).resolve().parent
N_PEEK = 3_000_000


def peek_barcodes(path, n=N_PEEK):
    seen = set()
    with gzip.open(path, "rt") as fh:
        k = 0
        for line in fh:
            if line[0] == "#":
                continue
            seen.add(line.split("\t", 4)[3])
            k += 1
            if k >= n:
                break
    return seen


libs = []

# ---------------------------------------------------------------- Becker et al. 2022
lab = []
for comp in ("epithelial", "stromal", "immune"):
    d = pd.read_csv(DL / f"becker_labels/{comp}_celltypes_atac.tsv", sep="\t")
    d["compartment"] = comp
    lab.append(d)
lab = pd.concat(lab, ignore_index=True)
lab["barcode"] = lab.Cell.str.split("#").str[1]
dup = lab.duplicated(["Sample", "barcode"])
if dup.any():
    raise SystemExit(f"duplicate Becker cells across label files: {int(dup.sum())}")
raw = (DL / "becker_labels/hubmap_htan_metadata_atac_and_rna_final.csv").read_bytes().decode().replace("\r\n", "\n")
meta = pd.read_csv(io.StringIO(raw.replace("\r", "\n")))
meta = meta.dropna(subset=["ATAC_Sample"]).drop_duplicates("ATAC_Sample").set_index("ATAC_Sample")
files = [ln.strip() for ln in open(HERE / "inputs/gse201336_files.txt") if ln.strip()]
label_samples = sorted(lab.Sample.unique())
assigned = {}
for f in files:
    base = re.sub(r"_\d{8}$", "", f.replace("_fragments.tsv.gz", "").split("_", 1)[1])
    cands = [s for s in label_samples if s == base or re.fullmatch(re.escape(base) + r"-R\d", s)]
    if not cands:
        print("no labels for", f, flush=True)
        continue
    if len(cands) == 1 and sum(1 for g in files if re.sub(r"_\d{8}$", "", g.replace("_fragments.tsv.gz", "").split("_", 1)[1]) == base) == 1:
        assigned[f] = (cands[0], np.nan)
        continue
    seen = peek_barcodes(DL / "gse201336" / f)
    frac = {s: lab.loc[lab.Sample == s, "barcode"].isin(seen).mean() for s in cands}
    best = max(frac, key=frac.get)
    print(f, {k: round(v, 3) for k, v in frac.items()}, "->", best, flush=True)
    if frac[best] < 0.5:
        print("  no label sample matched (best below 0.5); library not used", flush=True)
        continue
    assigned[f] = (best, frac[best])
used = pd.Series({f: s for f, (s, _) in assigned.items()})
if used.duplicated().any():
    raise SystemExit(f"label sample matched twice: {used[used.duplicated(keep=False)].to_dict()}")
rows = []
for f, (s, frac) in assigned.items():
    m = meta.loc[s]
    sub = lab[lab.Sample == s]
    state = m.DiseaseState
    if state == "Adenocarcinoma" and s.startswith("A015-C-001"):
        cls = "excluded_no_neoplasia"      # metadata record no neoplasia in the profiled piece
    elif state == "Adenocarcinoma":
        cls = "carcinoma"
    elif state == "Normal":
        cls = "normal_donor"
    elif state == "Unaffected":
        cls = "fap_unaffected" if str(m.Dysplasia).strip().lower() == "n" else "fap_unaffected_dysplasia"
    elif state == "Polyp":
        cls = "polyp"
    else:
        raise SystemExit(f"unknown disease state {state} for {s}")
    rows.append(pd.DataFrame({"library": f, "barcode": sub.barcode.to_numpy(), "donor": sub.Donor.to_numpy(),
                              "sample": s, "sample_class": cls,
                              "group": (sub.compartment.str[:3] + ":" + sub.CellType).to_numpy()}))
    libs.append(dict(dataset="becker", library=f, sample=s, donor=m.Donor, sample_class=cls,
                     location=m.Location, dissociation=m.Dissociation, n_cells=len(sub), match_frac=frac))
becker = pd.concat(rows, ignore_index=True)
becker.to_csv(OUT / "becker.tsv.gz", sep="\t", index=False)
print("becker cells", len(becker), "libraries", becker.library.nunique(), flush=True)

# ---------------------------------------------------------------- GSE273194
m = pd.read_csv(DL / "gse273194_labels/scATAC_cell_metadata.csv")
files = [ln.strip() for ln in open(HERE / "inputs/gse273194_files.txt") if ln.strip()]
rows = []
for f in files:
    s = f.replace("_fragments.tsv.gz", "").split("_", 1)[1]
    sub = m[m.Sample_ID == s]
    if sub.empty:
        raise SystemExit(f"no GSE273194 labels for {s}")
    rows.append(pd.DataFrame({"library": f, "barcode": sub.barcode.to_numpy(), "donor": sub.Patient_ID.to_numpy(),
                              "sample": s, "sample_class": "normal_control",
                              "group": (sub.lineage.str[:3] + ":" + sub.cluster_label1).to_numpy()}))
    libs.append(dict(dataset="gse273194", library=f, sample=s, donor=sub.Patient_ID.iloc[0],
                     sample_class="normal_control", location="ascending colon", dissociation="nuclei",
                     n_cells=len(sub), match_frac=np.nan))
g273 = pd.concat(rows, ignore_index=True)
g273.to_csv(OUT / "gse273194.tsv.gz", sep="\t", index=False)
print("gse273194 cells", len(g273), flush=True)

# ---------------------------------------------------------------- GSE184462
m = pd.read_csv(DL / "gse184462_labels/GSE184462_metadata.tsv.gz", sep="\t")
files = [ln.strip() for ln in open(HERE / "inputs/gse184462_files.txt") if ln.strip()]
rows = []
for f in files:
    tissue = re.sub(r"_rep\d+_fragments.bed.gz$", "", f.split("_", 1)[1])
    rep = re.search(r"_rep(\d+)_", f).group(1)
    s = f"{tissue}_{rep}"
    sub = m[m["sample"] == s]
    if sub.empty:
        raise SystemExit(f"no GSE184462 labels for {s}")
    donor = re.search(r"(SM-[A-Z0-9]+)", s).group(1)
    rows.append(pd.DataFrame({"library": f, "barcode": sub.cellID.str.split("+").str[1].to_numpy(), "donor": donor,
                              "sample": s, "sample_class": "normal_gtex", "group": sub["cell type"].to_numpy()}))
    libs.append(dict(dataset="gse184462", library=f, sample=s, donor=donor, sample_class="normal_gtex",
                     location=tissue.split("_SM-")[0], dissociation="nuclei", n_cells=len(sub), match_frac=np.nan))
g184 = pd.concat(rows, ignore_index=True)
g184.to_csv(OUT / "gse184462.tsv.gz", sep="\t", index=False)
print("gse184462 cells", len(g184), flush=True)

# ---------------------------------------------------------------- TCGA COAD (malignant cells of the cancer-only object)
with h5py.File(DL / "tcga/tcga_canceronly_top50klogtfidf_221011.h5ad", "r") as fh:
    o = fh["obs"]
    ids = np.array([x.decode() for x in o["_index"][:]])
    cats = np.array([x.decode() for x in o["Sample"]["categories"][:]])
    samp = cats[o["Sample"]["codes"][:]]
coad = np.char.startswith(samp, "scATAC_COAD_")
rows = []
for s in sorted(set(samp[coad])):
    sel = samp == s
    bcs = np.array([i.split("#", 1)[1] for i in ids[sel]])
    f = f"{s}.fragments.tsv.gz"
    rows.append(pd.DataFrame({"library": f, "barcode": bcs, "donor": s, "sample": s, "sample_class": "tcga_coad",
                              "group": "mal:malignant"}))
    libs.append(dict(dataset="tcga", library=f, sample=s, donor=s, sample_class="tcga_coad", location="colon",
                     dissociation="nuclei", n_cells=int(sel.sum()), match_frac=np.nan))
tcga = pd.concat(rows, ignore_index=True)
tcga.to_csv(OUT / "tcga.tsv.gz", sep="\t", index=False)
print("tcga cells", len(tcga), "libraries", tcga.library.nunique(), flush=True)

pd.DataFrame(libs).sort_values(["dataset", "library"]).to_csv(OUT / "libraries.tsv", sep="\t", index=False)
print("done", flush=True)
