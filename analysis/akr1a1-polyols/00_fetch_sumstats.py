#!/usr/bin/env python3
"""Read slices of GWAS Catalog harmonised summary statistics by remote tabix (called from fetch_data.sh).

Writes, under DATA/akr1a1-polyols/dl/:
  sumstats_pos/<GCST>.tsv     the header line and every row at chr1:45,566,639 (rs2229540) for
                              - the 1,091 non-ratio CLSA plasma metabolites of European ancestry (Chen et al. 2023)
                              - GCKD plasma and urine metabolites (Schlosser et al. 2023) listed in GCKD below
  sumstats_region/<GCST>.tsv  the header line and every row in chr1:44,500,000-47,000,000 for CLSA erythritol and ribitol
  sumstats_studies.tsv        the accessions requested, with trait, cohort and sample size from the study table

A file that exists is not fetched again. A lookup that returns no row still writes the header, so absence is recorded.
A failed lookup raises (no silent gaps).
"""
import concurrent.futures as cf
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "akr1a1-polyols" / "dl"
STUDIES = DL / "gwascat_20261208" / "gwas-catalog-download-studies-v1.0.3.1.tsv"
POS = ("1", 45566639)                      # rs2229540, GRCh38
REGION = ("1", 44500000, 47000000)
CLSA_PMID, GCKD_PMID = "36635386", "37277652"
REGION_ACC = {"GCST90199667": "erythritol", "GCST90199642": "ribitol"}
GCKD = ["GCST90265086", "GCST90265909", "GCST90265320", "GCST90265182",   # plasma erythritol, ribitol, gulonate, glucuronate
        "GCST90265087", "GCST90265910", "GCST90265321", "GCST90265183",   # urine erythritol, ribitol, gulonate, glucuronate
        "GCST90265176"]                                                   # urine glucarate

TABIX = os.environ.get("TABIX") or shutil.which("tabix") or str(Path(sys.executable).with_name("tabix"))


def url_for(acc):
    n = int(acc.replace("GCST", ""))
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/"
            f"{acc}/harmonised/{acc}.h.tsv.gz")


def header(url):
    """The harmonised files start with a plain (not '#') header line; read it with a ranged request."""
    for _ in range(5):
        r = subprocess.run(f"curl -sf --max-time 120 -r 0-65535 '{url}' | gzip -dc 2>/dev/null | head -1",
                           shell=True, capture_output=True, text=True)
        h = r.stdout.strip()
        if h.startswith("chromosome"):
            return h
    raise RuntimeError(f"could not read header of {url}")


def fetch(acc, region, dest):
    if dest.exists() and dest.stat().st_size > 0:
        return acc, "have"
    url = url_for(acc)
    h = header(url)
    with tempfile.TemporaryDirectory() as tmp:       # tabix caches the remote index in the working directory
        err = ""
        for _ in range(5):
            r = subprocess.run([TABIX, url, region], capture_output=True, text=True, cwd=tmp, timeout=600)
            if r.returncode == 0:
                break
            err = r.stderr[-300:]
        else:
            raise RuntimeError(f"tabix failed for {acc} {region}: {err}")
    rows = [l for l in r.stdout.splitlines() if l.strip()]
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(".part")
    part.write_text(h + "\n" + "".join(l + "\n" for l in rows))
    part.rename(dest)
    return acc, f"{len(rows)} rows"


def main():
    st = pd.read_csv(STUDIES, sep="\t", dtype=str, keep_default_na=False)
    st = st.rename(columns={"PUBMED ID": "pmid", "STUDY ACCESSION": "acc", "DISEASE/TRAIT": "trait",
                            "INITIAL SAMPLE SIZE": "sample", "FULL SUMMARY STATISTICS": "full"})
    clsa = st[(st.pmid == CLSA_PMID) & st["sample"].str.contains("European") & ~st.trait.str.contains(" ratio")]
    if len(clsa) != 1091 or (clsa.full != "yes").any():
        raise RuntimeError(f"expected 1,091 CLSA non-ratio European studies with full statistics, found {len(clsa)}")
    gckd = st[st.acc.isin(GCKD)]
    if len(gckd) != len(GCKD):
        raise RuntimeError("GCKD accessions missing from the study table")
    req = pd.concat([clsa.assign(cohort="CLSA"), gckd.assign(cohort="GCKD")])
    req = req[["acc", "cohort", "trait", "sample", "pmid"]].sort_values("acc").reset_index(drop=True)
    (DL / "sumstats_studies.tsv").write_text(req.to_csv(sep="\t", index=False))

    jobs = [(a, f"{POS[0]}:{POS[1]}-{POS[1]}", DL / "sumstats_pos" / f"{a}.tsv") for a in req.acc]
    jobs += [(a, f"{REGION[0]}:{REGION[1]}-{REGION[2]}", DL / "sumstats_region" / f"{a}.tsv") for a in REGION_ACC]
    todo = [j for j in jobs if not (j[2].exists() and j[2].stat().st_size > 0)]
    print(f"{len(jobs)} lookups, {len(todo)} to fetch", flush=True)
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get("FETCH_THREADS", "8"))) as ex:
        futs = [ex.submit(fetch, *j) for j in todo]
        for i, f in enumerate(cf.as_completed(futs), 1):
            acc, msg = f.result()
            if i % 50 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)} {acc} {msg}", flush=True)
    empty = [j[0] for j in jobs if len(j[2].read_text().splitlines()) < 2]
    if empty:
        print(f"WARNING: {len(empty)} lookups returned no row at the requested position: {empty[:10]}", flush=True)


if __name__ == "__main__":
    main()
