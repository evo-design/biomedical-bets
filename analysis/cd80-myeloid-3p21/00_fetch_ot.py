"""Extract every Open Targets Platform 26.12 credible set that contains rs758800 (variant 3_52495250_T_C), with its
study, gene, cell type, lead variant, and the posterior probability of rs758800, into
$BB_DATA/cd80-myeloid-3p21/dl/opentargets/ot2612_rs758800_credible_sets.tsv (kept if it exists and is non-empty).

Source: the release's bulk parquet tables credible_set_variant (20 files, about 4.3 GB), credible_set, study, and
target at https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<table>/. Each file is downloaded to a
temporary directory, filtered, and deleted. If OT_MIRROR names a local directory that holds a verbatim copy of
.../26.12/output/, the files are read from there instead.

Needs pyarrow and requests.
"""
import os
import re
import sys
import tempfile
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

VARIANT = "3_52495250_T_C"
BASE = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
DEST = DATA / "cd80-myeloid-3p21" / "dl" / "opentargets" / "ot2612_rs758800_credible_sets.tsv"
UA = {"User-Agent": "generic-research-client"}
MIRROR = os.environ.get("OT_MIRROR")


def get(url, **kw):
    for a in range(5):
        try:
            r = requests.get(url, headers=UA, timeout=600, **kw)
            r.raise_for_status()
            return r
        except requests.RequestException as e:
            if a == 4:
                raise
            print(f"WARNING: {type(e).__name__} {e} for {url}; retrying in {60 * (a + 1)} s", flush=True)
            time.sleep(60 * (a + 1))


def files(table):
    if MIRROR:
        out = sorted(str(p) for p in (Path(MIRROR) / table).glob("*.parquet"))
    else:
        names = sorted(set(re.findall(r'href="([^"/]+\.parquet)"', get(f"{BASE}/{table}/").text)))
        out = [f"{BASE}/{table}/{n}" for n in names]
    if not out:
        raise RuntimeError(f"no parquet files found for {table}")
    return out


def read_filtered(table, column, values, columns):
    """Rows of an Open Targets table whose `column` is in `values`, keeping `columns`."""
    parts = []
    for src in files(table):
        if MIRROR:
            t = pq.read_table(src, columns=columns)
        else:
            with tempfile.TemporaryDirectory() as td:
                local = Path(td) / Path(src).name
                with get(src, stream=True) as r, open(local, "wb") as fo:
                    for chunk in r.iter_content(1 << 22):
                        fo.write(chunk)
                t = pq.read_table(local, columns=columns)
                time.sleep(0.6)
        t = t.filter(pc.is_in(t[column], value_set=pa.array(sorted(values))))
        # dictionary-encoded columns (uint8 indices) do not convert to pandas; decode them to plain strings
        t = pa.table({c: (t[c].cast(t[c].type.value_type) if pa.types.is_dictionary(t[c].type) else t[c])
                      for c in t.column_names})
        print(f"{table}/{Path(src).name}: {t.num_rows} rows", flush=True)
        parts.append(t.to_pandas())
    import pandas as pd
    return pd.concat(parts, ignore_index=True)


if DEST.exists() and DEST.stat().st_size > 0:
    print("have", DEST)
    sys.exit(0)
csv = read_filtered("credible_set_variant", "variantId", {VARIANT},
                    ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta", "reportedStandardError",
                     "pValueMantissa", "pValueExponent"])
if csv.empty:
    raise RuntimeError(f"no credible set contains {VARIANT}")
cs = read_filtered("credible_set", "id", set(csv.credibleSetId),
                   ["id", "studyId", "studyType", "leadVariantId", "fineMappingMethod"])
st = read_filtered("study", "studyId", set(cs.studyId),
                   ["studyId", "projectId", "traitFromSource", "geneId", "biosampleId", "condition", "nSamples"])
genes = {g for g in st.geneId if isinstance(g, str)}
tg = read_filtered("target", "id", genes, ["id", "approvedSymbol"]) if genes else None
out = csv.merge(cs.rename(columns={"id": "credibleSetId"}), on="credibleSetId", how="left", validate="1:1")
out = out.merge(st, on="studyId", how="left", validate="m:1")
if tg is not None:
    out = out.merge(tg.rename(columns={"id": "geneId", "approvedSymbol": "gene"}), on="geneId", how="left")
if out.studyId.isna().any():
    raise RuntimeError("credible sets without a study row")
out = out.sort_values(["studyType", "gene", "projectId", "credibleSetId"], na_position="last")
DEST.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(str(DEST) + ".part", sep="\t", index=False)
os.rename(str(DEST) + ".part", DEST)
print(f"wrote {len(out)} credible sets -> {DEST}")
