"""An alternate per-nucleus comparison in Velmeshev's own prefrontal samples."""
from pathlib import Path
import re
import sys
import zlib

import numpy as np
import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA

raw = DATA / HERE.name
meta = pd.read_table(raw / "vel.meta.tsv", usecols=[
    "Dataset", "Individual", "Region", "Age", "Age_Range", "Lineage", "Sex", "PMI"
], dtype=str)

# UCSC stores each gene as a compressed vector, in order of the cell metadata.
for gene in ["LHX6", "SCN1A"]:
    blob = zlib.decompress((raw / f"vel.{gene}").read_bytes())
    start = int.from_bytes(blob[:2], "little") + 2
    assert blob[2:start].decode() == gene
    values = np.frombuffer(blob, dtype="<u4", offset=start)
    assert len(values) == len(meta)
    meta[gene] = values

frame = meta[(meta.Dataset == "Velmeshev") & meta.Age_Range.str.endswith("years")
             & meta.Region.isin(["BA9", "BA46", "PFC"]) & meta.Lineage.isin(["IN", "ExNeu"])].copy()
# Age strings begin with the number of completed years, except "55 days", etc.
frame["years"] = frame.Age.str.extract(r"^(\d+)")[0].astype(int)
frame.loc[frame.Age.str.fullmatch(r"\d+ days"), "years"] = 0
assert frame.loc[frame.Age_Range == "0-1 years", "years"].eq(0).all()
frame = frame[frame.years < 18]
frame = frame[(frame.Lineage == "ExNeu") | (frame.LHX6 > 0)]
f = frame.groupby(["Individual", "Region", "years", "Lineage"]).SCN1A.agg(["sum", "size"]).unstack()
assert f.index.get_level_values("Individual").is_unique and f.notna().all().all()
p = pd.DataFrame(index=f.index)
for cell in ["ExNeu", "IN"]:
    p[cell + "_nuclei"] = f["size", cell]
    p[cell + "_counts"] = f["sum", cell]
    p[cell + "_mean"] = f["sum", cell] / f["size", cell]
p["ratio"] = p.ExNeu_mean / p.IN_mean
# Possible sample overlap only. Coarse metadata matches cannot identify a donor.
people = openpyxl.load_workbook(raw / "table1.xlsx", read_only=True)["B"]
herring = set()
for r in people.values:
    if not (r[1] and isinstance(r[0], int)):
        continue
    age = str(r[3])
    if re.fullmatch(r"\d+d", age):                 # infants, age in days
        year = int(age[:-1]) // 365
    elif re.match(r"[\d.]+yr", age):               # "15yr", "1.5yr (627d)": completed years
        year = int(float(age.split("y")[0]))
    else:                                          # fetal and adult rows
        continue
    if year < 18:
        herring.add((year, r[5], float(r[7])))
attrs = frame.drop_duplicates("Individual").set_index("Individual")
p["possible_match"] = [(r.years, r.Sex[0], float(r.PMI)) in herring for r in attrs.loc[
    p.index.get_level_values("Individual")].itertuples()]
p.reset_index().sort_values("years").to_csv(HERE / "results/velmeshev.tsv", sep="\t", index=False)
