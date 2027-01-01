#!/usr/bin/env python3
"""Download every public input of analysis/fam117b-cystatin-c into DATA/fam117b-cystatin-c/dl (existing files kept).

Sources
  Pan-UK Biobank summary statistics (public S3 bucket), European-ancestry columns, read by remote tabix over
    GRCh37 chr2:202,700,000-204,300,000 for cystatin C, creatinine, urea, and four blood counts
  eQTLGen cis-eQTL results (2019-12-11 release, FDR < 0.05), whole file
  Akbari et al. 2023 Sysmex blood cell morphology GWAS (GWAS Catalog, PubMed 37596262), harmonised files read by
    remote tabix over GRCh38 chr2:202,620,000-202,627,000, and the study list from the GWAS Catalog REST API
  Loya et al. 2025 UK Biobank Olink GWAS (GWAS Catalog), same window, for cystatin C, three kidney-filtered proteins,
    and 31 lysosomal proteins
  FinnGen release 12 summary statistics for chronic kidney disease and sarcoidosis (public bucket), same window
  BloodVariome supplementary tables (Lopez de Lapuente Portilla et al. 2026, Europe PMC preprint PPR1217052)
  Pan-UK Biobank phenotype manifest and FinnGen release 12 manifest (sample sizes and case counts)
"""
import json
import os
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "fam117b-cystatin-c" / "dl"
PANUKB = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files"
PANUKB_FIELDS = {"30720": "biomarkers", "30700": "biomarkers", "30670": "biomarkers", "30130": "continuous",
                 "30000": "continuous", "30140": "continuous", "30120": "continuous"}
PANUKB_REGION = ("2", 202700000, 204300000)          # GRCh37
GWAS_REGION = ("2", 202620000, 202627000)            # GRCh38, around rs10208580 and rs72926952
EQTLGEN = ("https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
           "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
FINNGEN = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{}.gz"
FINNGEN_ENDPOINTS = ["N14_CHRONKIDNEYDIS", "D3_SARCOIDOSIS"]
MANIFESTS = {   # sample sizes and case counts
    "panukb_phenotype_manifest.tsv.bgz":
        "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz",
    "finngen_R12_manifest.tsv":
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv",
}
BLOODVARIOME = ("https://www.ebi.ac.uk/europepmc/webservices/rest/PPR1217052/supplementaryFiles",
                "EMS215071-supplement-Supplementary_Tables.xlsx")
# Akbari et al. 2023 study accessions (63 Sysmex traits)
AKBARI = [f"GCST9028{n}" for n in range(1192, 1255)]
# Loya et al. 2025 accessions: cystatin C, kidney-filtered proteins, and lysosomal proteins
LOYA = {
    "CST3": "GCST90468894", "B2M": "GCST90468409", "PTGDS": "GCST90470368", "AMBP": "GCST90468288",
    "CTSB": "GCST90468908", "CTSC": "GCST90468909", "CTSD": "GCST90468910", "CTSH": "GCST90468913",
    "CTSL": "GCST90468914", "CTSS": "GCST90468916", "CTSZ": "GCST90468918", "LGMN": "GCST90469766",
    "GRN": "GCST90469404", "PSAP": "GCST90470351", "NPC2": "GCST90470068", "TPP1": "GCST90470946",
    "GLA": "GCST90469354", "GLB1": "GCST90469355", "GUSB": "GCST90469421", "GBA": "GCST90469310",
    "ASAH1": "GCST90468373", "ACP5": "GCST90468203", "FUCA1": "GCST90469275", "NAGA": "GCST90469994",
    "IDUA": "GCST90469508", "IDS": "GCST90469507", "ARSA": "GCST90468368", "ARSB": "GCST90468369",
    "SMPD1": "GCST90470684", "PLA2G15": "GCST90470245", "PPT1": "GCST90470308", "DPP7": "GCST90469035",
    "SCPEP1": "GCST90470553", "RNASET2": "GCST90470481", "CHIT1": "GCST90468744",
}


def gcst_url(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/"
            f"harmonised/{acc}.h.tsv.gz")


def first_line(url):
    """Header line of a bgzipped file, from its first block."""
    req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
    data = urllib.request.urlopen(req, timeout=120).read()
    return zlib.decompressobj(31).decompress(data).split(b"\n")[0].decode()


def tabix(url, region, index=None):
    import pysam
    with tempfile.TemporaryDirectory() as tmp:     # pysam writes a downloaded .tbi into the working directory
        cwd = os.getcwd()
        os.chdir(tmp)
        try:
            tb = pysam.TabixFile(url, index=index) if index else pysam.TabixFile(url)
            return list(tb.fetch(*region))
        finally:
            os.chdir(cwd)


def retry(fn, *a, tries=4, **k):
    """EBI's file server sometimes refuses a connection; wait and try again, then fail loudly."""
    for i in range(tries):
        try:
            return fn(*a, **k)
        except (OSError, urllib.error.URLError) as e:
            if i == tries - 1:
                raise
            print(f"retrying after {type(e).__name__}: {e}", flush=True)
            time.sleep(20 * (i + 1))


def ok(p):
    return p.exists() and p.stat().st_size > 0


def main():
    DL.mkdir(parents=True, exist_ok=True)
    # Pan-UK Biobank
    (DL / "panukb").mkdir(exist_ok=True)
    for field, kind in PANUKB_FIELDS.items():
        p = DL / "panukb" / f"{kind}-{field}-both_sexes-irnt_chr2.tsv"
        if ok(p):
            continue
        url = f"{PANUKB}/{kind}-{field}-both_sexes-irnt.tsv.bgz"
        print("remote tabix", url, flush=True)
        tbi = DL / "panukb" / f"{kind}-{field}.tbi"
        urllib.request.urlretrieve(url + ".tbi", tbi)
        rows = tabix(url, PANUKB_REGION, index=str(tbi))
        if not rows:
            raise SystemExit(f"no Pan-UKB rows for {field}")
        p.write_text(first_line(url) + "\n" + "\n".join(rows) + "\n")
        tbi.unlink()
    # eQTLGen
    p = DL / EQTLGEN.rsplit("/", 1)[1]
    if not ok(p):
        print("downloading", EQTLGEN, flush=True)
        urllib.request.urlretrieve(EQTLGEN, p)
    # GWAS Catalog files (Akbari, Loya)
    (DL / "akbari").mkdir(exist_ok=True)
    (DL / "loya").mkdir(exist_ok=True)
    jobs = [(acc, DL / "akbari" / f"akbari_{acc}.tsv") for acc in AKBARI]
    jobs += [(acc, DL / "loya" / f"{acc}_{prot}.tsv") for prot, acc in sorted(LOYA.items())]
    for acc, p in jobs:
        if ok(p):
            continue
        url = gcst_url(acc)
        print("remote tabix", url, flush=True)
        rows = retry(tabix, url, GWAS_REGION)
        if not rows:
            raise SystemExit(f"no rows for {acc}")
        p.write_text(retry(first_line, url) + "\n" + "\n".join(rows) + "\n")
        time.sleep(2)
    meta = DL / "akbari" / "studies.tsv"
    if not ok(meta):
        lines = ["accession\ttrait\tinitial_sample_size"]
        for acc in AKBARI:
            u = f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}"
            d = json.load(urllib.request.urlopen(u, timeout=60))
            lines.append(f"{acc}\t{d['disease_trait']}\t{d['initial_sample_size']}")
            time.sleep(0.3)
        meta.write_text("\n".join(lines) + "\n")
    # FinnGen
    (DL / "finngen").mkdir(exist_ok=True)
    for ep in FINNGEN_ENDPOINTS:
        p = DL / "finngen" / f"finngen_R12_{ep}_chr2.tsv"
        if ok(p):
            continue
        url = FINNGEN.format(ep)
        tbi = DL / "finngen" / f"{ep}.tbi"
        urllib.request.urlretrieve(url + ".tbi", tbi)
        rows = tabix(url, GWAS_REGION, index=str(tbi))
        p.write_text(first_line(url) + "\n" + "\n".join(rows) + "\n")
        tbi.unlink()
    for name, url in MANIFESTS.items():
        if not ok(DL / name):
            print("downloading", url, flush=True)
            urllib.request.urlretrieve(url, DL / name)
    # BloodVariome supplementary tables (Europe PMC returns a zip of all supplementary files)
    p = DL / BLOODVARIOME[1]
    if not ok(p):
        import zipfile
        z = DL / "bloodvariome_supplementary.zip"
        urllib.request.urlretrieve(BLOODVARIOME[0], z)
        with zipfile.ZipFile(z) as zf:
            name = next(n for n in zf.namelist() if n.endswith(BLOODVARIOME[1]))
            p.write_bytes(zf.read(name))
    print("00_fetch: done")


if __name__ == "__main__":
    main()
