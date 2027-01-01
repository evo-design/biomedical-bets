"""Pull the web-API inputs: GTEx v8 eQTLs and the ClinicalTrials.gov record of the largest systemic ADAMTS5 inhibitor
trial. Files that already exist are kept.

Called by fetch_data.sh. Writes to DATA/adamts5-connective-tissue/dl/{gtex_v8,ctgov}/.
"""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "adamts5-connective-tissue" / "dl"
GTEX = "https://gtexportal.org/api/v2"
GENES = {"ADAMTS5": "ENSG00000154736.5", "ADAMTS1": "ENSG00000154734.14"}   # GENCODE v26 IDs used by GTEx v8
# Haplotype SNPs upstream of ADAMTS5 (GRCh38 alleles as in FinnGen R12 and GTEx v8)
HAP = {"rs235929": "chr21_27264365_G_C_b38", "rs235931": "chr21_27266812_G_C_b38", "rs235932": "chr21_27267676_G_A_b38",
       "rs235933": "chr21_27268346_A_G_b38", "rs235934": "chr21_27268431_A_T_b38", "rs237045": "chr21_27270906_A_G_b38"}


def get_json(url, tries=4):
    """GET a JSON document; returns (status, body). Raises after repeated network failures."""
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "bb-analysis"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.status, json.load(r)
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace")
            if e.code in (429, 500, 502, 503, 504) and k < tries - 1:
                time.sleep(5 * (k + 1))
                continue
            return e.code, {"error_body": body[:2000]}
        except (urllib.error.URLError, TimeoutError) as e:
            if k == tries - 1:
                raise RuntimeError(f"network failure for {url}: {e!r}")
            time.sleep(5 * (k + 1))


def save(obj, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    json.dump(obj, open(tmp, "w"), indent=0, sort_keys=True)
    tmp.rename(path)


def gtex_tissues():
    p = DL / "gtex_v8" / "tissues.json"
    if p.exists():
        return json.load(open(p))
    st, d = get_json(f"{GTEX}/dataset/tissueSiteDetail?datasetId=gtex_v8&itemsPerPage=250")
    if st != 200:
        raise RuntimeError(f"GTEx tissue list failed: {st} {d}")
    save(d, p)
    return d


def gtex_significant(gene):
    p = DL / "gtex_v8" / f"sig_{gene}.json"
    if p.exists():
        return
    rows, page = [], 0
    while True:
        q = urllib.parse.urlencode({"gencodeId": GENES[gene], "datasetId": "gtex_v8", "itemsPerPage": 250, "page": page})
        st, d = get_json(f"{GTEX}/association/singleTissueEqtl?{q}")
        if st != 200:
            raise RuntimeError(f"GTEx singleTissueEqtl failed for {gene} page {page}: {st} {d}")
        rows += d["data"]
        if page + 1 >= d["paging_info"]["numberOfPages"]:
            break
        page += 1
    if d["paging_info"]["totalNumberOfItems"] != len(rows):
        raise RuntimeError(f"GTEx paging mismatch for {gene}: {len(rows)} rows, {d['paging_info']}")
    save({"gene": gene, "gencodeId": GENES[gene], "data": rows}, p)
    print(f"GTEx v8 significant eQTLs for {gene}: {len(rows)}")


def gtex_dyneqtl(pairs):
    """Per-variant eQTL effect (NES, its standard error, P) for (variant, gene, tissue) triples."""
    p = DL / "gtex_v8" / "dyneqtl.json"
    if p.exists():
        return
    out = []
    for rs, gene, tissue in pairs:
        q = urllib.parse.urlencode({"gencodeId": GENES[gene], "variantId": HAP[rs], "tissueSiteDetailId": tissue,
                                    "datasetId": "gtex_v8"})
        st, d = get_json(f"{GTEX}/association/dyneqtl?{q}")
        rec = {"rsid": rs, "variantId": HAP[rs], "gene": gene, "tissue": tissue, "http_status": st}
        if st == 200:
            rec.update({k: d.get(k) for k in ("nes", "error", "pValue", "tStatistic", "maf", "homoRefCount",
                                               "hetCount", "homoAltCount")})
        else:
            # The API refuses genes that are not expressed in a tissue; kept as a record, reported downstream.
            print(f"WARNING: dyneqtl {rs} {gene} {tissue}: HTTP {st} {str(d)[:200]}", flush=True)
            rec["message"] = str(d)[:500]
        out.append(rec)
        time.sleep(0.2)
    save(out, p)
    print(f"GTEx v8 dyneqtl records: {len(out)} ({sum(r['http_status'] == 200 for r in out)} with HTTP 200)")


def ctgov():
    p = DL / "ctgov" / "NCT03595618.json"
    if p.exists():
        return
    st, d = get_json("https://clinicaltrials.gov/api/v2/studies/NCT03595618")
    if st != 200:
        raise RuntimeError(f"ClinicalTrials.gov failed: {st} {d}")
    save(d, p)
    print("ClinicalTrials.gov NCT03595618 saved")


def main():
    t = gtex_tissues()
    eqtl_tissues = sorted(x["tissueSiteDetailId"] for x in t["data"]
                          if x.get("eqtlSampleSummary", {}).get("totalCount", 0) >= 70)
    if len(eqtl_tissues) != 49:
        raise RuntimeError(f"expected the 49 GTEx v8 eQTL tissues, got {len(eqtl_tissues)}")
    for g in GENES:
        gtex_significant(g)
    pairs = [("rs235929", g, ti) for g in GENES for ti in eqtl_tissues]
    pairs += [(rs, g, ti) for rs in sorted(HAP) if rs != "rs235929" for g in GENES
              for ti in ("Ovary", "Testis", "Cells_Cultured_fibroblasts")]
    gtex_dyneqtl(pairs)
    ctgov()


if __name__ == "__main__":
    main()
