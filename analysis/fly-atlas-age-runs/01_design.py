"""Parse the GEO series matrix of GSE218661: one row per deposited library (tissue, sex, age, replicate, sequencing
run from the "batch" field), and the run map (tissue x sex x age -> run)."""
import gzip
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import RES, SERIES, write_tsv  # noqa: E402

rows = {}
with gzip.open(SERIES, "rt") as f:
    for line in f:
        if line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession"):
            k = line.split("\t")[0][1:]
            rows[k] = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            key = v[0].split(":")[0].strip().lower()
            rows[key] = [x.split(":", 1)[1].strip() for x in v]
d = pd.DataFrame(rows)
p = d["Sample_title"].str.extract(r"^(Male|Female)_(head|body)_adult_(\d+)dWT_Hongjie_(S\d+)_S\d+$")
if p.isna().any().any():
    raise ValueError("unparsed sample titles: " + str(d.loc[p.isna().any(axis=1), "Sample_title"].tolist()))
d["sex_t"], d["tissue_t"], d["age_t"], d["rep"] = p[0].str.lower(), p[1], p[2].astype(int), p[3]
# the title and the characteristics fields must agree
assert (d["sex_t"] == d["sex"].str.lower()).all() and (d["tissue_t"] == d["tissue"]).all()
assert (d["age_t"] == d["age"].str.rstrip("d").astype(int)).all()
d["run"] = d["batch"].str.replace("AFCA_RUN", "", regex=False).astype(int)
out = pd.DataFrame({"gsm": d["Sample_geo_accession"], "title": d["Sample_title"], "tissue": d["tissue_t"],
                    "sex": d["sex_t"], "age": d["age_t"], "rep": d["rep"], "batch": d["batch"], "run": d["run"]})
out = out.sort_values(["tissue", "sex", "age", "rep"]).reset_index(drop=True)
write_tsv(out, RES / "samples.tsv")
g = out.groupby(["tissue", "sex", "age"])
m = g.agg(n_samples=("gsm", "size"), n_runs=("run", "nunique"), run=("run", "first")).reset_index()
write_tsv(m, RES / "run_map.tsv")
print(m.pivot_table(index=["tissue", "sex"], columns="age", values="run").to_string())
print("libraries per run:", out.groupby("run").size().to_dict())
