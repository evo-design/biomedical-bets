"""Parse the GSE223748 series matrix into a sample table and convert the beta matrix to parquet (both cached in WORK)."""
import gzip
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.csv as pcsv  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
from common import DL, WORK  # noqa: E402

WORK.mkdir(parents=True, exist_ok=True)
meta_out = WORK / "sample_metadata.tsv.gz"
beta_out = WORK / "datBetaNormalized.parquet"

rows, chars = {}, []
with gzip.open(DL / "GSE223748_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        if line.startswith("!series_matrix_table_begin"):
            break
        if not line.startswith("!Sample_"):
            continue
        parts = line.rstrip("\n").split("\t")
        key, vals = parts[0][1:], [p.strip('"') for p in parts[1:]]
        if key == "Sample_characteristics_ch1":
            chars.append(vals)
        elif key not in rows:
            rows[key] = vals
n = len(rows["Sample_title"])
meta = pd.DataFrame({k: rows[k] for k in ("Sample_title", "Sample_geo_accession", "Sample_source_name_ch1",
                                          "Sample_organism_ch1")})
cd = [dict() for _ in range(n)]
for cr in chars:
    if len(cr) != n:
        raise ValueError("characteristics row of unexpected length")
    for i, v in enumerate(cr):
        if v and ": " in v:
            k, val = v.split(": ", 1)
            cd[i][k] = val
meta = pd.concat([meta, pd.DataFrame(cd)], axis=1)
meta["basename"] = meta["Sample_title"].str.extract(r"(\d{9,}_R\d\dC\d\d)\s*$")[0]
if meta["basename"].isna().any():
    raise ValueError(f"{meta['basename'].isna().sum()} sample titles without an array basename")
meta.to_csv(meta_out, sep="\t", index=False)
print("samples", n, "characteristic keys", sorted(set().union(*[set(c) for c in cd])), flush=True)

if beta_out.exists() and beta_out.stat().st_size > 0:
    print("have", beta_out)
else:
    t0 = time.time()
    with gzip.open(DL / "GSE223748_datBetaNormalized.csv.gz", "rt") as fh:
        header = [h.strip('"') for h in fh.readline().rstrip("\n").split(",")]
    types = {c: pa.float32() for c in header[1:]}
    types[header[0]] = pa.string()
    tab = pcsv.read_csv(DL / "GSE223748_datBetaNormalized.csv.gz",
                        convert_options=pcsv.ConvertOptions(column_types=types, null_values=["NA", ""]),
                        read_options=pcsv.ReadOptions(block_size=1 << 26))
    tab = tab.rename_columns(["CGid"] + tab.column_names[1:])
    nulls = sum(tab.column(c).null_count for c in tab.column_names[1:])
    print("beta", tab.shape, "nulls", nulls, round(time.time() - t0), "s", flush=True)
    pq.write_table(tab, str(beta_out) + ".part", compression="zstd")
    Path(str(beta_out) + ".part").rename(beta_out)
    missing = set(tab.column_names[1:]) - set(meta["basename"])
    if missing:
        raise ValueError(f"{len(missing)} beta columns without metadata")
