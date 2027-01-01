"""Run manifest: every sequencing run of GSE293224, GSE261866 and GSE326777, joined to its GEO sample.

genotype = 1: the run is genotyped (first 4,000,000 R1 reads). All GSE293224 and GSE326777 runs are genotyped. Of
GSE261866, six runs are genotyped (the two duplicated runs, hc_pmn12, and three further runs as positive controls);
the others are represented by their read-identical GSE326777 copies, which is checked from read names (step 05_people.py).
genotype = 0: only the first 100,000 R1 reads are fetched, for read identity.
Writes results/run_manifest.tsv.
"""
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DL, RES, series_matrix

GENO_261866 = {"sle_pmn5", "sle_pmn13", "hc_pmn12", "hc_pmn10", "sle_pmn8", "sle_pmn14"}


def ena(project):
    return pd.read_csv(DL / "ena" / f"{project}.tsv", sep="\t")


out = []
m = series_matrix("GSE293224").set_index("gsm")
for _, r in ena("PRJNA1243381").iterrows():
    s = m.loc[r.sample_alias]
    out.append(dict(series="GSE293224", run=r.run_accession, gsm=r.sample_alias, title=s.title,
                    library=s.description1.replace("Library name: ", ""), group_char=s.genotype, batch=s.batch,
                    read_count=r.read_count, genotype=1))
m = series_matrix("GSE326777").set_index("gsm")
for _, r in ena("PRJNA1446898").iterrows():
    s = m.loc[r.sample_alias]
    d = dict(kv.split("=", 1) for kv in re.findall(r"\w+=[^;]+", s.description2))
    out.append(dict(series="GSE326777", run=r.run_accession, gsm=r.sample_alias, title=s.title,
                    library=s.description1.replace("Library name: ", ""), group_char=d["group"], batch="",
                    read_count=r.read_count, genotype=1, donor_id=d["donor_id"], sample_id=d["sample_id"]))
m = series_matrix("GSE261866").set_index("gsm")
for _, r in ena("PRJNA1089226").iterrows():
    s = m.loc[r.sample_alias]
    out.append(dict(series="GSE261866", run=r.run_accession, gsm=r.sample_alias, title=s.title,
                    library=s.description1, group_char=s["disease state"], batch="", read_count=r.read_count,
                    genotype=int(s.title in GENO_261866)))
df = pd.DataFrame(out)
assert df.run.is_unique and len(df) == 140, len(df)
df = df.sort_values(["series", "run"]).reset_index(drop=True)
df.to_csv(RES / "run_manifest.tsv", sep="\t", index=False)
print(df.groupby("series").agg(runs=("run", "size"), genotyped=("genotype", "sum")))
