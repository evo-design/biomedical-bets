"""GWAS Catalog (UCSC hg38 table): associations within +/-1 Mb of ADAMTS5, osteoarthritis rows on chromosome 21, and the
published connective-tissue associations at the haplotype upstream of ADAMTS5.

Input:  DATA/adamts5-connective-tissue/dl/ucsc/gwasCatalog.txt.gz, PUBLIC/raw/gencode_v44_annotation.gtf.gz
Output: results/gwas_catalog.json, results/gwas_window_rows.tsv, results/gwas_chr21_oa_rows.tsv
"""
import csv
import gzip
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "adamts5-connective-tissue" / "dl"
COLS = ["bin", "chrom", "chromStart", "chromEnd", "name", "pubMedID", "author", "pubDate", "journal", "title", "trait",
        "initSample", "replSample", "region", "genes", "riskAllele", "riskAlFreq", "pValue", "pValueDesc", "orOrBeta",
        "ci95", "platform", "cnv"]          # UCSC gwasCatalog table schema (23 columns; pValue is text such as 7E-9)
OA = re.compile(r"osteoarthritis", re.I)
OA_RELATED = re.compile(r"osteoarthritis|arthroplasty|joint replacement|loosening", re.I)


def gene_coords(names):
    out = {}
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 9)
            if c[2] != "gene":
                continue
            m = re.search(r'gene_name "([^"]+)"', c[8])
            if m and m.group(1) in names:
                out[m.group(1)] = {"chrom": c[0], "start": int(c[3]), "end": int(c[4]), "strand": c[6]}
    missing = set(names) - set(out)
    if missing:
        raise RuntimeError(f"genes not found in GENCODE v44: {missing}")
    return out


def main():
    genes = gene_coords({"ADAMTS5", "ADAMTS1", "APP", "CYYR1", "HMGCR"})
    g5 = genes["ADAMTS5"]
    lo, hi = g5["start"] - 1_000_000, g5["end"] + 1_000_000
    n_rows, max_date, window, chr21_oa, oa_pubs = 0, "", [], [], {}
    with gzip.open(DL / "ucsc" / "gwasCatalog.txt.gz", "rt", errors="strict") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) != len(COLS):
                raise RuntimeError(f"unexpected column count {len(c)} in GWAS Catalog line {n_rows + 1}")
            r = dict(zip(COLS, c))
            n_rows += 1
            max_date = max(max_date, r["pubDate"])
            if OA.search(r["trait"]):
                oa_pubs[r["pubMedID"]] = oa_pubs.get(r["pubMedID"], 0) + 1
            if r["chrom"] != "chr21":
                continue
            pos = int(r["chromEnd"])           # 1-based position of the SNP
            r["pos"] = pos
            if lo <= pos <= hi:
                window.append(r)
            if OA.search(r["trait"]):
                chr21_oa.append(r)
    if not window:
        raise RuntimeError("no GWAS Catalog rows in the ADAMTS5 window")

    def dist_to_gene(pos):
        if g5["start"] <= pos <= g5["end"]:
            return 0
        return min(abs(pos - g5["start"]), abs(pos - g5["end"]))

    win_oa = [r for r in window if OA.search(r["trait"])]
    win_oa_related = [r for r in window if OA_RELATED.search(r["trait"])]
    gw_oa21 = sorted([r for r in chr21_oa if float(r["pValue"]) <= 5e-8], key=lambda r: dist_to_gene(r["pos"]))
    nearest = gw_oa21[0]
    # published connective-tissue rows at the haplotype
    hap = [r for r in window if r["name"] in ("rs235929", "rs235931", "rs235932", "rs237045", "rs235933", "rs235934")]
    ct = [r for r in window if re.search(r"prolapse|hernia|dupuytren", r["trait"], re.I)]

    def ci(s):
        m = re.match(r"\[([\d.]+)-([\d.]+)\]", s)
        return (float(m.group(1)), float(m.group(2))) if m else (None, None)

    pub = {}
    for r in hap:
        lo_ci, hi_ci = ci(r["ci95"])
        key = f"{r['author'].split()[0]}_{r['name']}"
        rec = {"rsid": r["name"], "pmid": r["pubMedID"], "author": r["author"], "pubDate": r["pubDate"], "trait": r["trait"],
               "risk_allele": r["riskAllele"], "pValueStr": r["pValue"], "pValue": float(r["pValue"]),
               "or_or_beta": float(r["orOrBeta"]) if r["orOrBeta"] not in ("", "NA") else None,
               "ci95_text": r["ci95"], "ci_lo": lo_ci, "ci_hi": hi_ci, "initSample": r["initSample"],
               "replSample": r["replSample"]}
        pub[key] = rec
    # Pujol-Gualdo 2022: OR per rs235929-C (the ADAMTS5-raising allele); invert for the lowering allele (G)
    pg = pub["Pujol-Gualdo_rs235929"]
    assert pg["risk_allele"] == "rs235929-C"
    pg_low = {"or": 1 / pg["or_or_beta"], "ci_lo": 1 / pg["ci_hi"], "ci_hi": 1 / pg["ci_lo"]}
    # Matsunami 2024 row: OR per rs235929-G; the sample column lists Japanese and European cases (cross-ancestry)
    mt = pub["Matsunami_rs235929"]
    assert mt["risk_allele"] == "rs235929-G"
    # Riesmeijer 2024: beta per rs235931-C, reported as a decrease (log odds); risk allele G lowers ADAMTS5 (see 04)
    rm = pub["Riesmeijer_rs235931"]
    rm_low = {"or": math.exp(rm["or_or_beta"]), "ci_lo": math.exp(rm["ci_lo"]), "ci_hi": math.exp(rm["ci_hi"])}

    def nums(s):
        return [int(x.replace(",", "")) for x in re.findall(r"(\d[\d,]*) [A-Za-z]", s)]

    out = {
        "gwascat_n_rows_file": n_rows, "gwascat_max_pubdate": max_date,
        "adamts5_start": g5["start"], "adamts5_end": g5["end"], "adamts5_strand": g5["strand"],
        "adamts1_start": genes["ADAMTS1"]["start"], "adamts1_end": genes["ADAMTS1"]["end"],
        "adamts1_adamts5_gap_kb": round((g5["start"] - genes["ADAMTS1"]["end"]) / 1e3),
        "hap_rs235929_pos": 27264365,
        "hap_to_adamts5_tss_kb": round((27264365 - g5["end"]) / 1e3, 0),
        "genes": genes,
        "window": [lo, hi],
        "window_n_rows": len(window), "window_n_snps": len({r["name"] for r in window}),
        "window_n_oa_rows": len(win_oa), "window_n_oa_related_rows": len(win_oa_related),
        "window_oa_related": [{k: r[k] for k in ("name", "pos", "trait", "pValue", "author")} for r in win_oa_related],
        "chr21_n_oa_rows": len(chr21_oa), "chr21_n_oa_rows_gw": len(gw_oa21),
        "nearest_gw_oa": {k: nearest[k] for k in ("name", "pos", "trait", "pValue", "author", "pubDate", "pubMedID")},
        "nearest_gw_oa_dist_mb": round(dist_to_gene(nearest["pos"]) / 1e6, 2),
        "oa_rows_hatzikotoulas2025_pmid40205036": oa_pubs.get("40205036", 0),
        "connective_rows_in_window": [{k: r[k] for k in ("name", "pos", "trait", "pValue", "riskAllele", "orOrBeta",
                                                         "ci95", "author")} for r in ct],
        "published": pub,
        "pujol_gualdo_or_raising": pg["or_or_beta"], "pujol_gualdo_ci_raising": [pg["ci_lo"], pg["ci_hi"]],
        "pujol_gualdo_or_lowering": round(pg_low["or"], 3),
        "pujol_gualdo_ci_lowering": [round(pg_low["ci_lo"], 3), round(pg_low["ci_hi"], 3)],
        "pujol_gualdo_p": pg["pValue"], "pujol_gualdo_cases_controls": nums(pg["initSample"]),
        "matsunami_or_lowering": mt["or_or_beta"], "matsunami_ci_lowering": [mt["ci_lo"], mt["ci_hi"]],
        "matsunami_p": mt["pValue"], "matsunami_sample_numbers": nums(mt["initSample"]),
        "riesmeijer_beta_rs235931C": rm["or_or_beta"], "riesmeijer_p": rm["pValue"],
        "riesmeijer_or_lowering": round(rm_low["or"], 3),
        "riesmeijer_ci_lowering": [round(rm_low["ci_lo"], 3), round(rm_low["ci_hi"], 3)],
        "riesmeijer_initial_numbers": nums(rm["initSample"]), "riesmeijer_replication_numbers": nums(rm["replSample"]),
    }
    json.dump(out, open(RES / "gwas_catalog.json", "w"), indent=1, sort_keys=True)
    keep = ["name", "pos", "trait", "pValue", "riskAllele", "orOrBeta", "ci95", "author", "pubDate", "pubMedID"]
    with open(RES / "gwas_window_rows.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(keep)
        for r in sorted(window, key=lambda r: (r["pos"], r["name"], r["trait"], r["pubMedID"], r["pValue"])):
            w.writerow([r[k] for k in keep])
    with open(RES / "gwas_chr21_oa_rows.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(keep + ["pValue"])
        for r in sorted(chr21_oa, key=lambda r: (r["pos"], r["name"], r["trait"], r["pubMedID"], r["pValue"])):
            w.writerow([r[k] for k in keep] + [r["pValue"]])
    print(json.dumps({k: v for k, v in out.items() if k not in ("published", "genes", "connective_rows_in_window")},
                     indent=1))


if __name__ == "__main__":
    main()
