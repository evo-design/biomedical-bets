"""Dates and order of the GEO files, and the descriptor's Zenodo copies of the same sections.

Checks how the 2024 files line up with the records: whether the 16 count-matrix file names, taken in sample accession
order, are in plain sorted order (file names begin with the donor identifier), whether the record titles are, and
whether each record's 2024 histology image carries the same dbGaP slide-sample name as its matrix. Donor identifiers
are not written out.
"""
import json
import re

import pandas as pd

from common import D, write

fl = pd.read_csv(D / "geo" / "filelist.txt", sep="\t")
fl = fl[fl["#Archive/File"] == "File"].copy()
fl["date"] = pd.to_datetime(fl.Time.str.split().str[0], format="%m/%d/%Y").dt.strftime("%Y-%m-%d")
fl["kind"] = fl.Name.str.extract(r"(raw_feature_bc_matrix\.h5|tissue_positions|scalefactors|tissue_lowres_image|"
                                 r"tissue_hires_image|\.jpg|\.tif)")[0]
assert fl.kind.notna().all(), fl[fl.kind.isna()].Name.tolist()
dates = fl.groupby(["kind", "date"]).size().reset_index(name="files")
series = (D / "geo" / "series_soft.txt").read_text()
extra = [dict(kind=f"series {k}", date=re.search(rf"!Series_{k} = (.*)", series).group(1).strip(), files=0)
         for k in ("submission_date", "last_update_date", "status")]
extra.append(dict(kind="accessed", date=(D / "geo" / "accessed.txt").read_text().strip(), files=0))
dates = pd.concat([dates, pd.DataFrame(extra)])
write(dates, "dates.tsv")
print(dates.to_string(index=False))

# order of attachment
fl["gsm"] = fl.Name.str.extract(r"^(GSM\d+)_")[0]
fl["dbgap"] = fl.Name.str.extract(r"-(Vis\d_S\d)[_.]")[0]
h5 = fl[fl.kind == "raw_feature_bc_matrix.h5"].sort_values("gsm")
img = fl[fl.kind.isin([".jpg", ".tif"])].sort_values("gsm")
soft = (D / "geo" / "samples_soft.txt").read_text().split("^SAMPLE = ")[1:]
titles = pd.Series({b.split("\n")[0].strip(): re.search(r"!Sample_title = (.*)", b).group(1).strip() for b in soft})
titles = titles.sort_index()
stem = h5.Name.str.replace(r"^GSM\d+_", "", regex=True).tolist()
order = pd.DataFrame([dict(check="matrix file names in accession order are sorted", value=stem == sorted(stem)),
                      dict(check="record titles in accession order are sorted", value=titles.tolist() == sorted(titles)),
                      dict(check="records whose 2024 image and matrix share a dbGaP name",
                           value=int((img.set_index("gsm").dbgap == h5.set_index("gsm").dbgap).sum())),
                      dict(check="records", value=len(titles))])
write(order, "file_order.tsv")
print(order.to_string(index=False))

z = json.load(open(D / "geo" / "zenodo_15177311.json"))
zt = pd.DataFrame([dict(file=f["key"], bytes=f["size"]) for f in z["files"]]).sort_values("file")
write(zt, "zenodo_files.tsv")
print(zt.to_string(index=False), "\ndistinct sizes:", zt.bytes.nunique(), "of", len(zt))
