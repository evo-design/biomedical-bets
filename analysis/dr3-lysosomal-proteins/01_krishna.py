"""Read the HLA-pQTL tables of Krishna et al. 2024 (UK Biobank Pharma Proteomics Project, Olink Explore 3072) and keep
the rows of the lysosome-pathway proteins.

Input : DATA/dr3-lysosomal-proteins/krishna/41467_2024_50583_MOESM4_ESM.zip (Supplementary Data 1-21, Excel 97 files)
Output: results/krishna_module.tsv  every row of ADA2, IGF2R, RNASE6, RNASET2, CPVL, PLA2G15 and CTSC in the tables below
Tables (legends in the zip): ST1 discovery lead per protein; ST11 lead in discovery and replication combined; ST6 lead
in the European replication subset; ST4 discovery lead after removing people with HLA-associated diseases; ST13 HLA
class II lead in the discovery cohort after conditioning on all two-field class I alleles; ST19 conditional
classical-allele rounds (discovery cohort).
Lead markers at DRB1 position 77 are named by the residues they test (for example AA_DRB1_77_..._PT, proline or
threonine). In Europeans position 77 is asparagine (N) or threonine (T) (02_drb1_residues.py), so 'beta_n77' gives the
effect with the sign of asparagine: beta when the tested residues include N, minus beta when they do not.
"""
import csv
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "dr3-lysosomal-proteins"
ZIP = OWN / "krishna" / "41467_2024_50583_MOESM4_ESM.zip"
WHEEL = OWN / "pylib" / "xlrd-2.0.1-py2.py3-none-any.whl"
RES = HERE / "results"
sys.path.insert(0, str(WHEEL))
import xlrd  # noqa: E402

TABLES = {  # label: (file number, sheet)
    "ST1": (1, "ST1"), "ST11": (11, "ST11"), "ST6": (6, "ST6"), "ST4": (4, "ST4_sumstats"), "ST13": (13, "ST13"),
    "ST19": (19, "ST19"),
}
PROTEINS = ["ADA2", "IGF2R", "RNASE6", "RNASET2", "CPVL", "PLA2G15", "CTSC"]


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


def beta_n77(allele, beta):
    if not allele.startswith("AA_DRB1_77_"):
        return float("nan")
    residues = allele.split("_")[-1]
    return beta if "N" in residues else -beta


RES.mkdir(exist_ok=True)
zf = zipfile.ZipFile(ZIP)
cols = ["table", "protein", "allele", "conditioned_on", "beta", "beta_CI_low", "beta_CI_high", "SE", "minus_log10P",
        "var_explained", "N"]
out = []
for lab, (n, name) in TABLES.items():
    for r in sheet(zf, n, name):
        p = protein(r)
        if p in PROTEINS:
            rec = {"table": lab, "protein": p, "allele": str(r["allele"]),
                   "conditioned_on": str(r.get("conditioned_on", "") or "").replace("NA", ""),
                   **{k: num(r[k]) for k in cols[4:]}}
            rec["beta_n77"] = beta_n77(rec["allele"], rec["beta"])
            out.append(rec)
missing = sorted({p for p in PROTEINS} - {d["protein"] for d in out if d["table"] == "ST11"})
if missing:
    raise RuntimeError(f"proteins missing from ST11: {missing}")
out.sort(key=lambda d: (d["table"], PROTEINS.index(d["protein"]), d["conditioned_on"].count(","), d["allele"]))
with open(RES / "krishna_module.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols + ["beta_n77"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    for d in out:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in d.items()})
print(f"wrote {RES / 'krishna_module.tsv'} ({len(out)} rows)")
for d in out:
    if d["table"] == "ST11":
        print(d["protein"], d["allele"], round(d["beta"], 4), round(d["beta_n77"], 4), round(d["minus_log10P"], 2),
              round(d["var_explained"], 4), int(d["N"]))
