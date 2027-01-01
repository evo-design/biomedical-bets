"""Parse the public matrices once and write compact intermediates.

GSE193677: raw gene counts -> library sizes and log2(CPM + 1) for every Ensembl gene with an HGNC symbol (float32);
the depositors' adjusted values (already on a log2 scale) for the same genes; the sample table from the series matrix.
GSE109142: per-sample TPM files -> one TPM matrix; sample table.
Usage: python 01_extract.py [NROWS]   (NROWS only for a quick test on the first genes)
"""
import gzip
import time
import io
import re
import sys
import tarfile

import numpy as np
import pandas as pd

from common import (ADJ, ADJM, COUNTS, E109, HGNC, LCPM, RAW2, SAMPLES, SAMPLES2, SERIES1, SERIES2, WORK,
                    series_meta, write_tsv)

T0 = time.time()
NROWS = int(sys.argv[1]) if len(sys.argv) > 1 else None
WORK.mkdir(parents=True, exist_ok=True)

# ---------- HGNC map ----------
h = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id", "locus_group"], dtype=str).dropna(subset=["ensembl_gene_id"])
e2s = dict(zip(h["ensembl_gene_id"], h["symbol"]))
pc = set(h.loc[h["locus_group"] == "protein-coding gene", "symbol"])

# ---------- GSE193677 sample table ----------
m = series_meta(SERIES1)
t = pd.DataFrame({
    "gsm": m["!Sample_geo_accession"],
    "title": m["!Sample_title"],
})
t["biopsy"] = t["title"].str.split(",").str[0].str.strip()
t["patient"] = t["biopsy"].str.replace(r"_Biopsy_\d+$", "", regex=True)
t["patient_num"] = t["patient"].str.extract(r"reGRID_(\d+)$")[0].astype(int)
# segment and inflammation as written in the sample title ("..., UC participants,Rectum NonI tissue")
tt = t["title"].str.extract(r",([A-Za-z]+) (NonI|I) tissue\s*$")
t["title_region"], t["title_type"] = tt[0], tt[1]
for col, key in [("region", "regionre"), ("disease_type", "diseasetypere"), ("ibd_disease", "ibd_disease"),
                 ("diseasebi", "diseasebi"), ("typere", "typere"), ("sex", "demographics_gender"),
                 ("age", "study_eligibility_age_at_endo"), ("nancy", "nancyindex"), ("ghas", "ghas_sum7")]:
    t[col] = m[key].values

# ---------- GSE193677 raw counts ----------
cnt = pd.read_csv(COUNTS, sep=" ", index_col=0, nrows=NROWS)
cnt.columns = [c.strip('"') for c in cnt.columns]
cnt.index = [str(i).strip('"').split(".")[0] for i in cnt.index]
lib = cnt.sum(axis=0)
t = t.set_index("biopsy")
missing = sorted(set(t.index) - set(cnt.columns))
extra = sorted(set(cnt.columns) - set(t.index))
if missing or extra:
    raise SystemExit(f"sample mismatch between series matrix and counts: {len(missing)} missing, {len(extra)} extra")
t["lib_size"] = lib.reindex(t.index).values
t["n_genes_detected"] = (cnt > 0).sum(axis=0).reindex(t.index).values
keep = [g for g in cnt.index if g in e2s]
sub = cnt.loc[keep]
sub.index = [e2s[g] for g in keep]
# one row per symbol: keep the Ensembl gene with the largest total count
tot = sub.sum(axis=1)
order = np.argsort(-tot.values, kind="stable")
sub = sub.iloc[order]
sub = sub[~sub.index.duplicated(keep="first")].sort_index()
lc = np.log2(sub.div(lib, axis=1) * 1e6 + 1).astype(np.float32)
lc = lc[t.index]  # columns in series-matrix order
lc.to_parquet(LCPM)
print(f"{time.time()-T0:.0f}s", "log2cpm", lc.shape, "genes in counts", cnt.shape[0], "with symbol", len(keep))
del cnt, sub

# ---------- GSE193677 adjusted values ----------
adj = pd.read_csv(ADJ, sep=" ", index_col=0, nrows=NROWS)
adj.columns = [c.strip('"') for c in adj.columns]
adj.index = [str(i).strip('"').split(".")[0] for i in adj.index]
if sorted(adj.columns) != sorted(t.index):
    raise SystemExit("adjusted-value columns differ from the sample table")
keep = [g for g in adj.index if g in e2s]
a = adj.loc[keep]
a.index = [e2s[g] for g in keep]
a = a[~a.index.duplicated(keep="first")].sort_index().astype(np.float32)[t.index]
a.to_parquet(ADJM)
print(f"{time.time()-T0:.0f}s", "adjusted", a.shape, "genes in file", adj.shape[0])
t["in_adjusted"] = True
t = t.reset_index()
cols = ["gsm", "biopsy", "patient", "patient_num", "title", "title_region", "title_type", "region", "typere",
        "disease_type", "ibd_disease", "diseasebi", "sex", "age", "nancy", "ghas", "lib_size", "n_genes_detected"]
write_tsv(t[cols], SAMPLES.name)

# ---------- GSE109142 ----------
m2 = series_meta(SERIES2)
s2 = pd.DataFrame({"gsm": m2["!Sample_geo_accession"], "title": m2["!Sample_title"],
                   "file": m2["!Sample_supplementary_file_1"].str.split("/").str[-1],
                   "diagnosis": m2["diagnosis"], "sex": m2["Sex"]})
cols2 = {}
with tarfile.open(RAW2) as tf:
    for mem in sorted(tf.getmembers(), key=lambda x: x.name):
        if not re.fullmatch(r"GSM\d+_[A-Za-z0-9_]+\.txt\.gz", mem.name):
            raise SystemExit(f"unexpected member {mem.name}")
        df = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(mem).read())), sep="\t", index_col=0)
        s = df.iloc[:, 0]
        s = s[~s.index.duplicated(keep="first")]
        cols2[mem.name] = s
E = pd.DataFrame(cols2).fillna(0.0)
s2 = s2.set_index("file").loc[sorted(cols2)].reset_index()
E = E[s2["file"].tolist()]
E.columns = s2["gsm"].tolist()
E = E.sort_index().astype(np.float32)
E.to_parquet(E109)
s2["protein_coding_genes_in_file"] = int(sum(g in pc for g in E.index))
write_tsv(s2[["gsm", "title", "file", "diagnosis", "sex", "protein_coding_genes_in_file"]], SAMPLES2.name)
print(f"{time.time()-T0:.0f}s", "GSE109142", E.shape)
