"""Extract the per-sample Salmon tables (GSE190756, and the blind mole rat kidney, liver, lung, and skin tables of
GSE181413) into WORK, and build the sample table from the 25 GSE190756 series matrices (results/samples.tsv)."""
import glob
import gzip
import os
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import BMR_TISSUES, DL, RES, WORK, write_tsv  # noqa: E402

for tar, sub, keep in (("GSE190756_RAW.tar", "gse190756", lambda n: n.endswith(".salmon.txt.gz")),
                       ("GSE181413_RAW.tar", "gse181413",
                        lambda n: ".BMR" in n and any(f"_{t}_" in n for t in BMR_TISSUES))):
    out = WORK / sub
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(DL / tar) as t:
        for mem in t.getmembers():
            if keep(mem.name) and not (out / mem.name).exists():
                t.extract(mem, out, filter="data")
    print(tar, len(list(out.glob("*.salmon.txt.gz"))), "tables", flush=True)

rows = []
for f in sorted(glob.glob(str(DL / "sm" / "GSE190756-GPL*_series_matrix.txt.gz"))):
    d = {}
    with gzip.open(f, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_"):
                k, *v = line.rstrip("\n").split("\t")
                if k in ("!Sample_title", "!Sample_geo_accession", "!Sample_organism_ch1", "!Sample_source_name_ch1"):
                    d[k] = [x.strip('"') for x in v]
    for i in range(len(d["!Sample_geo_accession"])):
        rows.append({"gsm": d["!Sample_geo_accession"][i], "title": d["!Sample_title"][i],
                     "organism": d["!Sample_organism_ch1"][i], "tissue": d["!Sample_source_name_ch1"][i].capitalize(),
                     "source": "GSE190756"})
S = pd.DataFrame(rows)
files = {os.path.basename(p).split("_")[0]: os.path.basename(p) for p in glob.glob(str(WORK / "gse190756" / "*.salmon.txt.gz"))}
S = S[S["gsm"].isin(files)].copy()
S["file"] = "gse190756/" + S["gsm"].map(files)
x = []
for p in sorted(glob.glob(str(WORK / "gse181413" / "*.salmon.txt.gz"))):
    b = os.path.basename(p)
    tag = b.split(".")[1]                       # e.g. BMR1_Kidney_S48
    x.append({"gsm": b.split("_")[0], "title": tag, "organism": "Spalax ehrenbergi",
              "tissue": tag.split("_")[1].capitalize(), "source": "GSE181413", "file": "gse181413/" + b})
S = pd.concat([S, pd.DataFrame(x)], ignore_index=True).sort_values(["source", "gsm"]).reset_index(drop=True)
write_tsv(S, RES / "samples.tsv")
print(S.groupby(["source", "tissue"]).size().to_string())
