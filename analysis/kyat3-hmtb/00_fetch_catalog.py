"""Download GWAS Catalog study records (REST API v2) and write the list of summary-statistic files to read.

Outputs (DATA/kyat3-hmtb/dl/catalog/):
  studies_36635386.json   every study of Chen et al. 2023 (CLSA plasma metabolome), paged from the API
  cohort_studies.json     the records of the studies listed in cohort_lookups.tsv (one request each)
  clsa_scan.tsv           the CLSA scan set (accession and trait)
  requests.tsv            accessions to read, with the region of each: the cohort studies (cohort_lookups.tsv; the
                          locus window or the span of the haplotype markers) plus the CLSA scan set (European
                          ancestry, every metabolite with full summary statistics, named or unknown, no ratios),
                          read at the anchor marker rs2765527 only
Existing non-empty files are kept, so a second run does not repeat the requests (cohort_studies.json is extended with
any study added to cohort_lookups.tsv and trimmed to the studies listed there).
"""
import csv
import json
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from common import ANCHOR, CHROM, MARKERS, SNP_HI, SNP_LO, WIN_HI, WIN_LO  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = DATA / "kyat3-hmtb" / "dl" / "catalog"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies"
CLSA_PUBMED = "36635386"
KEEP = ("accession_id", "disease_trait", "initial_sample_size", "discovery_ancestry", "cohort",
        "full_summary_stats_available", "full_summary_stats", "pubmed_id")


def get_json(url, tries=8):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return json.load(r)
        except Exception as e:  # retry with backoff, then fail loudly
            print(f"WARN {url} attempt {i + 1}: {e}", flush=True)
            if i == tries - 1:
                raise
            time.sleep(min(300, 10 * 2 ** i))


def write_json(obj, dest):
    tmp = dest.with_suffix(".part")
    json.dump(obj, open(tmp, "w"), indent=0, sort_keys=True)
    tmp.rename(dest)


def have(p):
    return p.exists() and p.stat().st_size > 0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    clsa = OUT / f"studies_{CLSA_PUBMED}.json"
    if have(clsa):
        print("have", clsa)
    else:
        recs, page = [], 0
        while True:
            d = get_json(f"{API}?pubmed_id={CLSA_PUBMED}&size=200&page={page}")
            recs += [{k: s.get(k) for k in KEEP} for s in d.get("_embedded", {}).get("studies", [])]
            page += 1
            print(f"page {page}/{d['page']['totalPages']}", flush=True)
            if page >= d["page"]["totalPages"]:
                break
        if len(recs) != d["page"]["totalElements"]:
            raise RuntimeError(f"expected {d['page']['totalElements']} CLSA studies, got {len(recs)}")
        write_json(sorted(recs, key=lambda r: r["accession_id"]), clsa)

    cohort = list(csv.DictReader(open(HERE / "cohort_lookups.tsv"), delimiter="\t"))
    cdest = OUT / "cohort_studies.json"
    old = {r["accession_id"]: r for r in json.load(open(cdest))} if have(cdest) else {}
    missing = [r["acc"] for r in cohort if r["acc"] not in old]
    for a in missing:   # request only the records not yet cached (one request each)
        old[a] = {k: get_json(f"{API}/{a}").get(k) for k in KEEP}
    recs = [old[r["acc"]] for r in cohort]
    if missing or len(old) != len(recs):   # keep exactly the studies listed in cohort_lookups.tsv
        write_json(recs, cdest)
    else:
        print("have", cdest)

    # check that every cohort accession is the trait we think it is
    crec = {r["accession_id"]: r for r in json.load(open(cdest))}
    for r in cohort:
        t = crec[r["acc"]]["disease_trait"]
        if r["trait_must_contain"].lower() not in t.lower():
            raise RuntimeError(f"{r['acc']}: catalog trait {t!r} does not contain {r['trait_must_contain']!r}")

    scan = []
    for s in json.load(open(clsa)):
        t = s["disease_trait"] or ""
        if ("European" in (s["initial_sample_size"] or "") and s["full_summary_stats_available"]
                and " ratio" not in t.lower()):
            scan.append(s["accession_id"])
    print(f"CLSA scan set: {len(scan)} metabolite studies (European ancestry, full summary statistics, no ratios)")
    with open(OUT / "clsa_scan.tsv", "w") as fo:
        fo.write("acc\ttrait\n")
        for s in sorted(json.load(open(clsa)), key=lambda r: r["accession_id"]):
            if s["accession_id"] in scan:
                fo.write(f"{s['accession_id']}\t{s['disease_trait']}\n")
    regions = {"window": (WIN_LO, WIN_HI), "snps": (SNP_LO, SNP_HI)}
    pos = MARKERS[ANCHOR][0]
    req = {a: ("clsa_scan", pos, pos) for a in scan}
    for r in cohort:  # a cohort read covers the anchor, so it replaces the scan read of the same accession
        lo, hi = regions[r["read"]]
        req[r["acc"]] = ("cohort", lo, hi)
    with open(OUT / "requests.tsv", "w") as fo:
        fo.write("acc\tset\tchrom\tstart\tend\n")
        for a in sorted(req):
            s, lo, hi = req[a]
            fo.write(f"{a}\t{s}\t{CHROM}\t{lo}\t{hi}\n")
    print(f"requests.tsv: {len(req)} rows")


if __name__ == "__main__":
    main()
