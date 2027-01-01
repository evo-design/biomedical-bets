#!/usr/bin/env python3
"""Build a deduplicated FAERS case table from the FDA quarterly ASCII extracts (2012 Q4 to 2026 Q3).

    python3 -I analysis/vegfr3-lymphoedema/01_build_faers.py [--workers N] [--quarters 2026q3,...] [--out DIR]

Reads ${BB_DATA:-data}/vegfr3-lymphoedema/faers_zips/faers_ascii_<q>.zip and writes, under
${BB_DATA:-data}/vegfr3-lymphoedema/faers/ (or --out):
  cases.parquet          one row per case kept: caseid, primaryid, quarter
  drug/<q>.parquet       caseid, drug_seq, role_cod, drugname, prod_ai (upper case, trimmed)
  reac/<q>.parquet       caseid, pt (MedDRA preferred term, lower case, trimmed)
  indi/<q>.parquet       caseid, indi_drug_seq, indi_pt (lower case, trimmed)
  build_summary.json     row counts, skipped malformed rows per file, deleted case ids
The build is skipped when build_summary.json already exists (delete the folder to rebuild).

Deduplication follows the FDA's advice for the quarterly files: case ids on any of the FDA deleted-case lists in
the zips are removed, and each remaining case id keeps one report, its latest version (largest FDA_DT, then largest
PRIMARYID, then latest quarter). Drug, reaction and indication rows are kept only for the retained (primaryid,
quarter) pairs. Fields are '$'-separated without quoting; rows with the wrong number of fields are skipped and
counted. Column names are normalised (lower case, byte-order marks and spaces removed).
"""
import argparse
import io
import json
import multiprocessing as mp
import re
import shutil
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

ZIPS = DATA / "vegfr3-lymphoedema" / "faers_zips"
KEEP = {
    "demo": ["primaryid", "caseid", "fda_dt"],
    "drug": ["primaryid", "caseid", "drug_seq", "role_cod", "drugname", "prod_ai"],
    "reac": ["primaryid", "caseid", "pt"],
    "indi": ["primaryid", "caseid", "indi_drug_seq", "indi_pt"],
}


def member(z, table):
    pat = re.compile(rf"(^|/){table}\d\dq[1-4](_new)?\.txt$", re.I)
    hits = [n for n in z.namelist() if pat.search(n)]
    if len(hits) != 1:
        raise RuntimeError(f"{z.filename}: expected one {table} file, found {hits}")
    return hits[0]


def read_table(z, name, keep):
    raw = z.read(name)
    first = raw.split(b"\n", 1)[0].decode("latin-1")
    cols = [re.sub(r"[^a-z_]", "", c.lower()) for c in first.rstrip("\r").split("$")]
    skipped = [0]

    def bad(row):
        skipped[0] += 1
        return "skip"

    present = [c for c in keep if c in cols]
    tbl = pacsv.read_csv(
        io.BytesIO(raw),
        read_options=pacsv.ReadOptions(encoding="latin-1", skip_rows=1, column_names=cols, block_size=1 << 26),
        parse_options=pacsv.ParseOptions(delimiter="$", quote_char=False, invalid_row_handler=bad),
        convert_options=pacsv.ConvertOptions(include_columns=present,
                                             column_types={c: pa.string() for c in present},
                                             strings_can_be_null=False))
    for c in keep:
        if c not in present:
            tbl = tbl.append_column(c, pa.array([""] * tbl.num_rows, pa.string()))
    return tbl.select(keep), skipped[0]


def to_int(arr):
    s = pc.utf8_trim_whitespace(arr)
    s = pc.if_else(pc.equal(s, ""), pa.scalar(None, pa.string()), s)
    return pc.cast(s, pa.int64())


def parse_quarter(job):
    """Parse one quarterly zip: write drug, reac and indi rows to tmp/<table>/<q>.parquet and return the demo keys."""
    zp, tmp = Path(job[0]), Path(job[1])
    q = zp.stem.replace("faers_ascii_", "")
    raw_rows, skipped, dels, dem = {}, {}, set(), None
    with zipfile.ZipFile(zp) as z:
        for n in z.namelist():
            if re.search(r"delet", n, re.I) and n.lower().endswith(".txt"):
                for line in z.read(n).decode("latin-1").splitlines():
                    s = line.strip().strip("$")
                    if s.isdigit():
                        dels.add(int(s))
        for t, keep in KEEP.items():
            tbl, nbad = read_table(z, member(z, t), keep)
            raw_rows[f"{t}_{q}"] = tbl.num_rows
            skipped[f"{t}_{q}"] = nbad
            if nbad:
                print(f"warning: {q} {t}: skipped {nbad} malformed rows", flush=True)
            cols = {"primaryid": to_int(tbl["primaryid"]), "caseid": to_int(tbl["caseid"])}
            if t == "demo":
                cols["fda_dt"] = to_int(tbl["fda_dt"])
                cols["quarter"] = pa.array([q] * tbl.num_rows, pa.string())
                dem = pa.table(cols)
                continue
            if t == "drug":
                cols["drug_seq"] = to_int(tbl["drug_seq"])
                cols["role_cod"] = pc.utf8_upper(pc.utf8_trim_whitespace(tbl["role_cod"]))
                cols["drugname"] = pc.utf8_upper(pc.utf8_trim_whitespace(tbl["drugname"]))
                cols["prod_ai"] = pc.utf8_upper(pc.utf8_trim_whitespace(tbl["prod_ai"]))
            elif t == "reac":
                cols["pt"] = pc.utf8_lower(pc.utf8_trim_whitespace(tbl["pt"]))
            else:
                cols["indi_drug_seq"] = to_int(tbl["indi_drug_seq"])
                cols["indi_pt"] = pc.utf8_lower(pc.utf8_trim_whitespace(tbl["indi_pt"]))
            (tmp / t).mkdir(exist_ok=True)
            pq.write_table(pa.table(cols), tmp / t / f"{q}.parquet", compression="zstd")
    return q, dem, dels, raw_rows, skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quarters", default="")
    ap.add_argument("--out", default=str(DATA / "vegfr3-lymphoedema" / "faers"))
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()
    out = Path(args.out)
    if (out / "build_summary.json").exists():
        print(f"have {out}/build_summary.json; skipping the build")
        return
    zips = sorted(ZIPS.glob("faers_ascii_*.zip"))
    if args.quarters:
        want = set(args.quarters.split(","))
        zips = [z for z in zips if z.stem.replace("faers_ascii_", "") in want]
    if not zips:
        raise RuntimeError(f"no FAERS zips under {ZIPS}")
    tmp = out / "tmp_by_quarter"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    summ = {"quarters": [], "raw_rows": {}, "skipped_rows": {}}
    deleted = set()
    demos = []
    jobs = [(str(zp), str(tmp)) for zp in zips]
    with mp.Pool(args.workers) as pool:
        for q, dem, dels, raw_rows, skipped in pool.imap(parse_quarter, jobs):
            summ["quarters"].append(q)
            summ["raw_rows"].update(raw_rows)
            summ["skipped_rows"].update(skipped)
            deleted |= dels
            demos.append(dem)
            print(f"{q}: demo rows {raw_rows[f'demo_{q}']:,}", flush=True)

    demo = pa.concat_tables(demos).to_pandas()
    summ["raw_demo_rows"] = int(len(demo))
    summ["raw_unique_caseids"] = int(demo.caseid.nunique())
    summ["deleted_caseids_listed"] = len(deleted)
    demo = demo.dropna(subset=["primaryid", "caseid"])
    is_del = demo.caseid.isin(deleted)
    summ["deleted_caseids_present"] = int(demo.loc[is_del, "caseid"].nunique())
    demo = demo[~is_del]
    demo["fda_dt"] = demo["fda_dt"].fillna(-1)
    demo = demo.sort_values(["caseid", "fda_dt", "primaryid", "quarter"], kind="mergesort")
    cases = demo.drop_duplicates("caseid", keep="last")[["caseid", "primaryid", "quarter"]]
    cases = cases.sort_values("caseid").reset_index(drop=True)
    summ["cases"] = int(len(cases))
    print(f"cases kept: {len(cases):,} (raw unique case ids {summ['raw_unique_caseids']:,}; "
          f"deleted ids present {summ['deleted_caseids_present']:,})", flush=True)
    pq.write_table(pa.Table.from_pandas(cases, preserve_index=False), out / "cases.parquet", compression="zstd")

    keep_by_q = {q: set(g.primaryid.tolist()) for q, g in cases.groupby("quarter")}
    summ["rows"] = {}
    for t in ["drug", "reac", "indi"]:
        (out / t).mkdir(exist_ok=True)
        n = 0
        for q in summ["quarters"]:
            tb = pq.read_table(tmp / t / f"{q}.parquet")
            ids = pa.array(sorted(keep_by_q.get(q, set())), pa.int64())
            tb = tb.filter(pc.is_in(tb["primaryid"], value_set=ids)).drop_columns(["primaryid"])
            pq.write_table(tb, out / t / f"{q}.parquet", compression="zstd")
            n += tb.num_rows
        summ["rows"][t] = n
        print(f"{t} rows kept: {n:,}", flush=True)
    shutil.rmtree(tmp)
    summ["total_skipped_rows"] = int(sum(summ["skipped_rows"].values()))
    (out / "build_summary.json").write_text(json.dumps(summ, indent=1, sort_keys=True) + "\n")
    print("done")


if __name__ == "__main__":
    main()
