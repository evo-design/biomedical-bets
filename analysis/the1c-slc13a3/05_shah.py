#!/usr/bin/env python3
"""Shah et al. 2023 (Nature Genetics) supplementary workbook: every TE-chimeric transcript of SLC13A3 in
Supplementary Table 1 (all 26,816 TE-chimeric transcripts with sample counts per TCGA tumour, TCGA normal and GTEx
tissue), and whether each appears in the other tables (Table 2 = tumour-specific transcripts).

Output: results/shah_rows.tsv (one row per SLC13A3 transcript in Table 1, plus sheet membership) and
results/shah_sheets.tsv (data rows per sheet)."""
import zipfile
import xml.etree.ElementTree as ET

import pandas as pd

from common import RES, BIG

XLSX = BIG / "shah2023" / "41588_2023_1349_MOESM3_ESM.xlsx"
M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
GENE = "SLC13A3"

z = zipfile.ZipFile(XLSX)
ss = []
with z.open("xl/sharedStrings.xml") as f:
    for ev, el in ET.iterparse(f):
        if el.tag == M + "si":
            ss.append("".join(t.text or "" for t in el.iter(M + "t")))
            el.clear()
wb = ET.parse(z.open("xl/workbook.xml")).getroot()
rels = {r.get("Id"): r.get("Target") for r in ET.parse(z.open("xl/_rels/workbook.xml.rels")).getroot()}


def col_index(ref):
    letters = "".join(c for c in ref if c.isalpha())
    n = 0
    for c in letters:
        n = n * 26 + ord(c) - 64
    return n - 1


def rows_of(sheet_path):
    with z.open(sheet_path) as f:
        for ev, el in ET.iterparse(f):
            if el.tag == M + "row":
                vals = {}
                for c in el.iter(M + "c"):
                    v = c.find(M + "v")
                    t = v.text if v is not None else ""
                    if c.get("t") == "s" and t:
                        t = ss[int(t)]
                    elif c.get("t") == "inlineStr":
                        t = "".join(x.text or "" for x in c.iter(M + "t"))
                    vals[col_index(c.get("r"))] = t
                el.clear()
                yield [vals.get(i, "") for i in range(max(vals) + 1)] if vals else []


ids_by_sheet, n_by_sheet, s1 = {}, {}, None
for sh in wb.iter(M + "sheet"):
    name = sh.get("name")
    path = "xl/" + rels[sh.get(R)].lstrip("/").replace("xl/", "")
    it = rows_of(path)
    next(it)                 # row 1: table title
    hdr = next(it)           # row 2: header
    data = [r for r in it if r and any(r)]
    n_by_sheet[name] = len(data)
    tid = hdr.index("Transcript ID") if "Transcript ID" in hdr else None
    ids_by_sheet[name] = {r[tid] for r in data if tid is not None and len(r) > tid}
    if name == "S1":
        s1 = pd.DataFrame([r + [""] * (len(hdr) - len(r)) for r in data], columns=hdr)
pd.DataFrame(sorted(n_by_sheet.items()), columns=["sheet", "data_rows"]).to_csv(RES / "shah_sheets.tsv", sep="\t",
                                                                                index=False)
g = s1[s1["Gene"] == GENE].copy()
keep = ["Transcript ID", "Subfam", "Chr TE", "Start TE", "End TE", "Location TE", "Gene", "Splice Target", "Strand",
        "SKCM_tumor", "SKCM_normal", "Tumor Total", "Normal Total", "GTEx Total"]
out = g[keep].copy()
gtex_cols = [c for c in s1.columns if c.endswith("_gtex")]
out["gtex_tissues_nonzero"] = [";".join(f"{c[:-5]}:{r[c]}" for c in gtex_cols if r[c] not in ("", "0"))
                               for _, r in g.iterrows()]
tum_cols = [c for c in s1.columns if c.endswith("_tumor")]
out["tumour_types_nonzero"] = [";".join(f"{c[:-6]}:{r[c]}" for c in tum_cols if r[c] not in ("", "0"))
                               for _, r in g.iterrows()]
for sh in sorted(ids_by_sheet):
    if sh != "S1":
        out[f"in_{sh}"] = out["Transcript ID"].isin(ids_by_sheet[sh])
out = out.sort_values("Transcript ID")
out.to_csv(RES / "shah_rows.tsv", sep="\t", index=False)
print(n_by_sheet, flush=True)
print(out.T.to_string(), flush=True)
print("done", flush=True)
