"""Extract the TCGA PanCanAtlas inputs for colorectal tumours from the raw open-access files (run through SLURM).

Reads DATA/ras-creatine-selection/dl/tcga/ and writes DATA/ras-creatine-selection/intermediate/:
  tcga_expr.tsv         15-character sample x genes, log2(EB++ value + 1); first column of a duplicated sample kept
  tcga_mc3_genes.tsv    MC3 calls in KRAS, NRAS and BRAF (sample, gene, class, protein change, VAF)
  tcga_mc3_samples.txt  samples with at least one coding call (these define "has mutation calls")
  tcga_samples.tsv      sample, patient, sample type, cancer type (CDR), sex, ABSOLUTE purity, has_expr, has_mut
MC3 calls are kept with FILTER in PASS, wga or native_wga_mix and a coding variant class (the PanCanAtlas driver-paper
convention; PASS alone drops most whole-genome-amplified colorectal samples).
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "ras-creatine-selection" / "dl" / "tcga"
OUT = DATA / "ras-creatine-selection" / "intermediate"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["CKB", "SLC6A8", "GAMT", "GATM", "EPCAM", "KRT8", "KRT18", "KRT19", "PTPRC"]

# --- EB++ expression, streamed ---
rna = {}
with open(DL / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv") as f:
    hdr = [h.strip('"') for h in f.readline().rstrip("\n").split("\t")[1:]]
    for line in f:
        sym = line.split("\t", 1)[0].strip('"').split("|")[0]
        if sym in GENES and sym not in rna:   # first row of a symbol kept
            rna[sym] = pd.to_numeric(pd.Series(line.rstrip("\n").split("\t")[1:]), errors="coerce").to_numpy()
missing = set(GENES) - set(rna)
if missing:
    raise SystemExit(f"genes missing from EB++ file: {missing}")
E = pd.DataFrame(rna, index=[h[:15] for h in hdr])[GENES]
E = E[~E.index.duplicated(keep="first")]
E = np.log2(E.clip(lower=0) + 1)
E.index.name = "sample"
E.sort_index().to_csv(OUT / "tcga_expr.tsv", sep="\t", float_format="%.6f")
print("expression samples", len(E), flush=True)

# --- MC3, streamed ---
CODING = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
          "In_Frame_Del", "In_Frame_Ins", "Translation_Start_Site", "Nonstop_Mutation"}
FILT = {"PASS", "wga", "native_wga_mix"}
mut_samples, rows = set(), []
with gzip.open(DL / "mc3.v0.2.8.PUBLIC.maf.gz", "rt") as f:
    h = f.readline().rstrip("\n").split("\t")
    iG, iC, iS, iP, iF = (h.index(k) for k in ("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode",
                                               "HGVSp_Short", "FILTER"))
    iR, iA = h.index("t_ref_count"), h.index("t_alt_count")
    for line in f:
        t = line.rstrip("\n").split("\t")
        if t[iF] not in FILT or t[iC] not in CODING:
            continue
        s = t[iS][:15]
        mut_samples.add(s)
        if t[iG] in ("KRAS", "NRAS", "BRAF"):
            ref, alt = float(t[iR]), float(t[iA])
            rows.append([s, t[iG], t[iC], t[iP], alt / (alt + ref) if alt + ref > 0 else np.nan])
M = pd.DataFrame(rows, columns=["sample", "gene", "vclass", "protein", "vaf"]).sort_values(["sample", "gene", "protein"])
M.to_csv(OUT / "tcga_mc3_genes.tsv", sep="\t", index=False, float_format="%.6f")
(OUT / "tcga_mc3_samples.txt").write_text("\n".join(sorted(mut_samples)) + "\n")
print("MC3 samples with coding calls", len(mut_samples), "| KRAS/NRAS/BRAF calls", len(M), flush=True)

# --- sample table ---
cdr = pd.read_excel(DL / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name=0)
cdr = cdr[["bcr_patient_barcode", "type", "gender"]].rename(columns={"bcr_patient_barcode": "patient", "type": "cancer_type"})
ab = pd.read_csv(DL / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
ab["sample"] = ab["array"].str[:15]
ab = ab[["sample", "purity"]].drop_duplicates("sample")
si = pd.DataFrame({"sample": sorted(set(E.index) | mut_samples)})
si["patient"] = si["sample"].str[:12]
si["sample_type_code"] = si["sample"].str[13:15]
si = si.merge(cdr, on="patient", how="left").merge(ab, on="sample", how="left")
si["has_expr"] = si["sample"].isin(set(E.index))
si["has_mut"] = si["sample"].isin(mut_samples)
si.to_csv(OUT / "tcga_samples.tsv", sep="\t", index=False, float_format="%.6f")
print("sample table", len(si), flush=True)
