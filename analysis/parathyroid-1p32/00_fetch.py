#!/usr/bin/env python3
"""Download (or extract by tabix) every public input of the parathyroid-1p32 analysis into DATA/parathyroid-1p32/.

Called by fetch_data.sh. Files that already exist and are non-empty are kept, so a second run downloads nothing.
Region extracts are read with tabix from a full local copy under DATA/parathyroid-1p32/full/ when one is present,
otherwise from the public URL (tabix reads remote bgzip files over HTTP). No step swallows errors: a failed
download or tabix call stops the run.

Coordinates: FinnGen and the GWAS Catalog harmonised files are GRCh38; Pan-UKBB, the original UK Biobank Olink PTH
file and the BioVU files are GRCh37.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

D = DATA / "parathyroid-1p32"
FULL = D / "full"
TABIX = shutil.which("tabix") or str(Path(sys.executable).with_name("tabix"))
UA = {"User-Agent": "biomedical-bets-analysis/1.0"}

PANUKBB = "https://pan-ukb-us-east-1.s3.amazonaws.com"
FINNGEN = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"
GWASCAT = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"

# Variants looked up (GRCh38 position, GRCh37 position).
TARGETS = {
    "rs112174050": ("1", 51115799, 51581471),   # European lead, risk allele T
    "rs41287288": ("1", 51294475, 51760147),    # European proxy (r2 = 1, 1000 Genomes EUR; 00b_fetch_ld.py), risk allele C
    "rs113487566": ("1", 51133366, 51599038),   # European proxy (r2 = 1, 1000 Genomes EUR; 00b_fetch_ld.py), risk allele T
    "rs78132596": ("1", 51115895, 51581567),    # African-ancestry lead, risk allele T
    "rs80219979": ("1", 51074138, 51539810),    # African-ancestry tag, risk allele G
    "rs184105748": ("1", 51118793, 51584465),   # C1orf185 stop-gain
    "rs6127099": ("20", 54114863, 52731402),    # CYP24A1 PTH control, PTH-raising allele T
    "rs73186030": ("3", 122294618, 122013465),  # CASR PTH control, PTH-raising allele T
    "rs4074995": ("5", 177370342, 176797343),   # RGS14 PTH control, PTH-raising allele G
}
REGION38 = ("1", 47_500_000, 54_500_000)
REGION37 = ("1", 49_000_000, 53_500_000)

PAN_PHENOS = ["biomarkers-30680-both_sexes-irnt", "biomarkers-30600-both_sexes-irnt", "biomarkers-30610-both_sexes-irnt",
              "biomarkers-30700-both_sexes-irnt", "biomarkers-30720-both_sexes-irnt", "biomarkers-30810-both_sexes-irnt",
              "biomarkers-30890-both_sexes-irnt", "icd10-E21-both_sexes", "phecode-252.1-both_sexes",
              "phecode-227.2-both_sexes", "phecode-585.3-both_sexes", "icd10-N20-both_sexes"]
FG_ENDPOINTS = ["E4_HYPERPARA", "E4_PARATHYRO", "CD2_BENIGN_PARATHYROID", "N14_CHRONKIDNEYDIS", "N14_RENFAIL", "N14_DIALYSIS"]
# GWAS Catalog harmonised files: accession -> (label, also extract the whole 1p32 region?)
GWASCAT_STUDIES = {
    "GCST90475693": ("MVP EUR hyperparathyroidism (phecode 252.1)", True),
    "GCST90476138": ("MVP EUR secondary hyperparathyroidism of renal origin (phecode 588.2)", False),
    "GCST90475692": ("MVP AFR hyperparathyroidism (phecode 252.1)", True),
    "GCST90476137": ("MVP AFR secondary hyperparathyroidism of renal origin (phecode 588.2)", False),
    "GCST90479894": ("MVP all-ancestry hyperparathyroidism (phecode 252.1)", False),
    "GCST90480386": ("MVP all-ancestry secondary hyperparathyroidism of renal origin (phecode 588.2)", False),
    "GCST90475176": ("MVP EUR calcium", True),
    "GCST90475175": ("MVP AFR calcium", True),
    "GCST90475174": ("MVP AMR calcium", False),
    "GCST90477331": ("MVP AMR hyperparathyroidism (phecode 252.1)", False),
    "GCST90475282": ("MVP EUR eGFR", False),
    "GCST90476724": ("MVP AFR eGFR", False),
    "GCST90476128": ("MVP EUR chronic kidney disease stage III (phecode 585.33)", False),
    "GCST90476127": ("MVP AFR chronic kidney disease stage III (phecode 585.33)", False),
    "GCST90475705": ("MVP EUR vitamin D deficiency (phecode 261.4)", False),
    "GCST90476145": ("MVP EUR kidney calculus (phecode 594.1)", False),
    "GCST90242201": ("INTERVAL SomaScan plasma PTH", False),
    "GCST90012717": ("BioVU serum phosphate", False),
    "GCST90473188": ("UK Biobank genomes hyperparathyroidism (ICD-10 E21)", False),
}
LOYA_PTH = "GCST90470372"                                    # UK Biobank Olink plasma PTH (GRCh37 original file)
HPA_TSV_MD5 = "d978a16f1d244d1a1568fc7863680787"              # HPA 26.0 rna_tissue_consensus.tsv (extracted)
BIOVU_RAW = ["GCST90012622", "GCST90012708", "GCST90012780"]  # BioVU calcium, intact PTH, 25-hydroxyvitamin D
ENCODE = ["ENCFF446LDJ", "ENCFF734BIA", "ENCFF475GRY", "ENCFF781DOS", "ENCFF412JKT", "ENCFF900EEO",
          "ENCFF426LEZ", "ENCFF610FFR", "ENCFF682YFS", "ENCFF819NRA", "ENCFF510WDK", "ENCFF022XUW"]
GTEX_VARIANTS = ["chr1_51115799_C_T_b38", "chr1_51133366_C_T_b38", "chr1_51294475_T_C_b38", "chr1_109274968_G_T_b38"]


def done(p):
    return p.exists() and p.stat().st_size > 0


def fetch(url, dest, tries=10):
    """Download url to dest (atomic), retrying transient failures; raise if all attempts fail."""
    if done(dest):
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    for i in range(tries):
        r = subprocess.run(["curl", "-sSfL", "--retry", "3", "-C", "-", "-A", UA["User-Agent"], "-o", str(tmp), url])
        if r.returncode == 0:
            tmp.rename(dest)
            print(f"downloaded {dest.name}", flush=True)
            return
        print(f"WARN curl rc {r.returncode} for {url} (attempt {i + 1})", file=sys.stderr, flush=True)
        time.sleep(15 * min(i + 1, 4))
    raise RuntimeError(f"download failed: {url}")


def tabix(src, region, header=False, tries=5):
    args = [TABIX] + (["-h"] if header else []) + [src, region]
    for i in range(tries):
        r = subprocess.run(args, capture_output=True, text=True, cwd=D / "tbi_cache")
        if r.returncode == 0:
            return r.stdout
        print(f"WARN tabix rc {r.returncode} {src} {region}: {r.stderr.strip()[:200]} (attempt {i + 1})", file=sys.stderr)
        time.sleep(20 * (i + 1))
    raise RuntimeError(f"tabix failed: {src} {region}")


def remote_header(url):
    r = subprocess.run(f"curl -sSf -r 0-262143 '{url}' | gzip -dc 2>/dev/null | head -1", shell=True,
                       capture_output=True, text=True)
    h = r.stdout.rstrip("\n")
    if not h:
        raise RuntimeError(f"could not read header of {url}")
    return h


def write(dest, text):
    tmp = dest.with_name(dest.name + ".part")
    tmp.write_text(text)
    tmp.rename(dest)


def gwascat_base(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    width = 8 if acc.startswith("GCST9") else 6
    return f"{GWASCAT}/GCST{lo:0{width}d}-GCST{lo + 999:0{width}d}/{acc}"


def main():
    for sub in ("full", "panukbb", "finngen", "gwascat", "loya", "biovu", "encode", "hpa", "finngen_api", "gtex", "tbi_cache"):
        (D / sub).mkdir(parents=True, exist_ok=True)

    # 1. Pan-UKBB: the full calcium file (genome-wide lead scan) and 1p32 region extracts of every phenotype.
    ca = FULL / "biomarkers-30680-both_sexes-irnt.tsv.bgz"
    if not done(ca):
        fetch(f"{PANUKBB}/sumstats_flat_files/{ca.name}", ca)
        # The index distributed with the flat files can miss rows in small-window queries; rebuild it.
        subprocess.run([TABIX, "-f", "-s", "1", "-b", "2", "-e", "2", "-S", "1", str(ca)], check=True)
    c, a, b = REGION37
    for ph in PAN_PHENOS:
        out = D / "panukbb" / f"{ph}.region.tsv"
        if done(out):
            continue
        local = FULL / f"{ph}.tsv.bgz"
        if done(local):
            src = str(local)
            hdr = subprocess.run(f"gzip -dc '{local}' | head -1", shell=True, capture_output=True, text=True).stdout.rstrip("\n")
        else:
            url = f"{PANUKBB}/sumstats_flat_files/{ph}.tsv.bgz"
            src = f"{url}##idx##{PANUKBB}/sumstats_flat_files_tabix/{ph}.tsv.bgz.tbi"
            hdr = remote_header(url)
        body = tabix(src, f"{c}:{a}-{b}")
        if not body.strip():
            raise RuntimeError(f"Pan-UKBB {ph}: no rows in {c}:{a}-{b}")
        write(out, hdr + "\n" + body)
        print(f"Pan-UKBB {ph}: {body.count(chr(10))} rows", flush=True)

    # 2. FinnGen R12 region extracts (GRCh38).
    c, a, b = REGION38
    for ep in FG_ENDPOINTS:
        out = D / "finngen" / f"{ep}.region.tsv"
        if done(out):
            continue
        local = FULL / f"finngen_R12_{ep}.gz"
        src = str(local) if done(local) else f"{FINNGEN}/finngen_R12_{ep}.gz"
        body = tabix(src, f"{c}:{a}-{b}", header=True)
        if body.count("\n") < 100:
            raise RuntimeError(f"FinnGen {ep}: too few rows")
        write(out, body)
        print(f"FinnGen {ep}: {body.count(chr(10))} rows", flush=True)

    # 3. FinnGen PheWeb: association of the lead with every R12 endpoint.
    fetch("https://r12.finngen.fi/api/variant/1:51115799-C-T", D / "finngen_api" / "variant_1-51115799-C-T.json")
    # Endpoint definition of FinnGen hyperparathyroidism (Risteys), kept for documentation.
    fetch("https://risteys.finngen.fi/endpoints/E4_HYPERPARA", D / "finngen_api" / "risteys_E4_HYPERPARA.html")

    # 4. GWAS Catalog harmonised files (GRCh38) by remote tabix, plus study metadata.
    for acc, (label, region) in GWASCAT_STUDIES.items():
        base = gwascat_base(acc)
        url = f"{base}/harmonised/{acc}.h.tsv.gz"
        out = D / "gwascat" / f"{acc}.targets.tsv"
        if not done(out):
            hdr = remote_header(url)
            lines = []
            for t, (ch, p38, _) in TARGETS.items():
                lines += [l for l in tabix(url, f"{ch}:{p38}-{p38}").splitlines() if l]
            write(out, hdr + "\n" + "".join(l + "\n" for l in lines))
            print(f"GWAS Catalog {acc} ({label}): {len(lines)} target rows", flush=True)
        if region:
            out = D / "gwascat" / f"{acc}.region.tsv"
            if not done(out):
                c, a, b = REGION38
                body = tabix(url, f"{c}:{a}-{b}")
                write(out, remote_header(url) + "\n" + body)
                print(f"GWAS Catalog {acc}: {body.count(chr(10))} region rows", flush=True)
        fetch(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}", D / "gwascat" / f"{acc}.study.json")

    # 5. UK Biobank Olink plasma PTH (Loya et al. 2025), original GRCh37 file, md5-checked.
    loya = D / "loya" / f"{LOYA_PTH}.tsv.gz"
    if not done(loya):
        base = gwascat_base(LOYA_PTH)
        fetch(f"{base}/{LOYA_PTH}.tsv.gz", loya)
        md5 = urllib.request.urlopen(urllib.request.Request(f"{base}/md5sum.txt", headers=UA), timeout=120).read().decode()
        want = [l.split()[0] for l in md5.splitlines() if l.strip().endswith(f"{LOYA_PTH}.tsv.gz")]
        got = hashlib.md5(loya.read_bytes()).hexdigest()
        if not want or want[0] != got:
            loya.unlink()
            raise RuntimeError(f"md5 mismatch for {LOYA_PTH}: {want} vs {got}")
    fetch(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{LOYA_PTH}", D / "gwascat" / f"{LOYA_PTH}.study.json")

    # 6. BioVU laboratory GWAS (Dennis et al. 2021), original GRCh37 files.
    for acc in BIOVU_RAW:
        fetch(f"{gwascat_base(acc)}/{acc}_buildGRCh37.tsv.gz", D / "biovu" / f"{acc}_buildGRCh37.tsv.gz")
        fetch(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}", D / "gwascat" / f"{acc}.study.json")

    # 7. ENCODE histone ChIP-seq peak files (GRCh38).
    for f in ENCODE:
        fetch(f"https://www.encodeproject.org/files/{f}/@@download/{f}.bed.gz", D / "encode" / f"{f}.bed.gz")
        fetch(f"https://www.encodeproject.org/files/{f}/?format=json", D / "encode" / f"{f}.json")

    # 8. Human Protein Atlas consensus tissue RNA, version 26.0 (the table is byte-identical to version 25's), with
    #    the MD5 of the extracted table checked.
    hz = D / "hpa" / "rna_tissue_consensus.tsv.zip"
    fetch("https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip", hz)
    ht = D / "hpa" / "rna_tissue_consensus.tsv"
    if not done(ht):
        with zipfile.ZipFile(hz) as z:
            name = [n for n in z.namelist() if n.endswith(".tsv")][0]
            write(ht, z.read(name).decode())
    got = hashlib.md5(ht.read_bytes()).hexdigest()
    if got != HPA_TSV_MD5:
        raise RuntimeError(f"md5 mismatch for {ht}: {got}, expected {HPA_TSV_MD5} (HPA version 26.0)")

    # 9. GTEx v8 single-tissue eQTL and sQTL associations of the lead and its proxies (SORT1 variant as control).
    for v in GTEX_VARIANTS:
        for kind in ("singleTissueEqtl", "singleTissueSqtl"):
            fetch(f"https://gtexportal.org/api/v2/association/{kind}?variantId={v}&datasetId=gtex_v8&itemsPerPage=250",
                  D / "gtex" / f"{kind}_{v}.json")

    # 10. GENCODE v44 gene annotation (shared public folder).
    gtf = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
    fetch("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz", gtf)
    print("fetch: done", flush=True)


if __name__ == "__main__":
    main()
