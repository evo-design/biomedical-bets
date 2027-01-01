"""Step 1: copy the needed sheets of the two Supplementary workbooks into plain TSV files under DATA/<slug>/tables/.

Wang et al. 2026 Supplementary Data 36 (reagents used), 37 (colocalisation), 38 (protein-metabolite-disease rows) and
39 (druggability); Eldjarn et al. 2023 Supplementary Tables 2 (SomaScan assays), 19 (Iceland SomaScan pQTLs) and 21
(UK Biobank Olink pQTLs). The header row is the first row with at least three non-empty cells; title rows above it are
skipped. Run with python -I (SLURM step, about 3 GB of memory for the 144 MB Eldjarn workbook).
"""
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import openpyxl  # noqa: E402
from common import DL, TAB  # noqa: E402

WANG = DL / "wang2026" / "41467_2026_74781_MOESM3_ESM.xlsx"
ELD = DL / "eldjarn2023" / "41586_2023_6563_MOESM3_ESM.xlsx"


def clean(v):
    if v is None:
        return ""
    if isinstance(v, float) and v.is_integer() and abs(v) < 1e15:
        return repr(v)
    return str(v).replace("\t", " ").replace("\r\n", " ").replace("\n", " ")


def dump(path, sheet, dest, keep=None):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    hdr, idx, n = None, None, 0
    with open(dest, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        for r in ws.iter_rows(values_only=True):
            vals = [clean(v) for v in r]
            if hdr is None:
                if sum(1 for v in vals if v) >= 3:
                    hdr = vals
                    norm = [re.sub(r"[\s_]+", "_", h).strip("_") for h in hdr]
                    idx = list(range(len(hdr))) if keep is None else [norm.index(re.sub(r"[\s_]+", "_", c)) for c in keep]
                    w.writerow([hdr[i] for i in idx])
                continue
            if not any(vals):
                continue
            w.writerow([vals[i] if i < len(vals) else "" for i in idx])
            n += 1
    wb.close()
    if n == 0:
        raise RuntimeError(f"{path.name}:{sheet} gave no data rows")
    print(f"{path.name}:{sheet} -> {dest.name}: {n} rows", flush=True)


TAB.mkdir(parents=True, exist_ok=True)
for s in ("S36", "S37", "S38", "S39"):
    dump(WANG, s, TAB / f"wang_{s}.tsv")
dump(ELD, "ST2_soma_assays", TAB / "eld_ST2.tsv")
dump(ELD, "ST19_somascan_pQTLs_smpnorm", TAB / "eld_ST19.tsv",
     keep=["SeqId", "gene_prot", "chr_prot", "TSS_prot", "variant", "chr_var", "pos_var", "cis_trans", "mLog10pval_adj"])
dump(ELD, "ST21_olink_ukb_bi_pQTLs", TAB / "eld_ST21.tsv",
     keep=["Chrom", "Pos", "OlinkID", "Affected Protein Gene name", "CisOrTrans", "rsName", "Log10 pval gc cor adj"])
