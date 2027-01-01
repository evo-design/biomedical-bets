"""Read the HLA-pQTL tables of Krishna et al. 2024 (UK Biobank Pharma Proteomics Project, Olink Explore 3072) and keep
the rows this analysis shows.

Input : DATA/dr4-soluble-cd21/krishna/41467_2024_50583_MOESM4_ESM.zip (Supplementary Data 1-21, Excel 97 files)
Output: results/krishna_cr2.tsv     every CR2 row of every table (one row per table and allele)
        results/krishna_dr4_led.tsv first-round classical-allele associations (ST19) whose allele is DRB1*04, plus the
                                    B-cell proteins FCRL1, CD22 and FCER2 at their DR4-haplotype rows
Tables (legends in the zip): ST1 discovery lead per protein; ST11 lead in discovery and replication combined; ST6 lead
in the European replication subset; ST4 discovery lead after removing people with HLA-associated diseases; ST13 HLA
class II lead after conditioning on all two-field class I alleles; ST19 conditional classical-allele rounds.
"""
import csv
import io
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "dr4-soluble-cd21"
ZIP = OWN / "krishna" / "41467_2024_50583_MOESM4_ESM.zip"
WHEEL = OWN / "pylib" / "xlrd-2.0.1-py2.py3-none-any.whl"
RES = HERE / "results"
sys.path.insert(0, str(WHEEL))
import xlrd  # noqa: E402

TABLES = {  # label: (file number, sheet)
    "ST1": (1, "ST1"), "ST11": (11, "ST11"), "ST6": (6, "ST6"), "ST4": (4, "ST4_sumstats"), "ST13": (13, "ST13"),
    "ST19": (19, "ST19"),
}
BCELL = ["FCRL1", "CD22", "FCER2"]


def sheet(zf, n, name):
    member = f"Supplementary_tables/Supplementary_Data{n}.xls"
    wb = xlrd.open_workbook(file_contents=zf.read(member))
    sh = wb.sheet_by_name(name)
    rows = [sh.row_values(i) for i in range(sh.nrows)]
    hdr = [str(h).strip() for h in rows[0]]
    out = [dict(zip(hdr, r)) for r in rows[1:]]
    if not out:
        raise RuntimeError(f"empty table {member}:{name}")
    return out


def protein(row):
    g = row.get("gene_short") or ""
    return str(g) if g else str(row["gene"]).replace(":", "_").split("_")[0]


def num(x):
    return float(x) if x not in ("", "NA", None) else float("nan")


RES.mkdir(exist_ok=True)
zf = zipfile.ZipFile(ZIP)
cols = ["table", "protein", "allele", "conditioned_on", "beta", "beta_CI_low", "beta_CI_high", "SE", "minus_log10P",
        "var_explained", "N"]
cr2, dr4 = [], []
for lab, (n, name) in TABLES.items():
    for r in sheet(zf, n, name):
        p = protein(r)
        rec = {"table": lab, "protein": p, "allele": str(r["allele"]),
               "conditioned_on": str(r.get("conditioned_on", "") or "").replace("NA", ""),
               **{k: num(r[k]) for k in cols[4:]}}
        if p == "CR2":
            cr2.append(rec)
        if lab == "ST19":
            first = rec["conditioned_on"] == ""
            if (first and rec["allele"].startswith("HLA_DRB1_04")) or (
                    p in BCELL and rec["allele"] in ("HLA_DRB1_04", "HLA_DQA1_03_01")):
                dr4.append(rec)
if not cr2:
    raise RuntimeError("no CR2 rows found")
for path, rows in [(RES / "krishna_cr2.tsv", cr2), (RES / "krishna_dr4_led.tsv", dr4)]:
    rows.sort(key=lambda d: (d["table"], d["protein"], d["allele"], d["conditioned_on"]))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for d in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in d.items()})
    print(f"wrote {path} ({len(rows)} rows)")
for d in cr2:
    print(d["table"], d["allele"], d["conditioned_on"], round(d["beta"], 4), round(d["minus_log10P"], 2), d["N"])
