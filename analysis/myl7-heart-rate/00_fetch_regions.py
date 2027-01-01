"""Fetch regional summary statistics around MYL7 p.Gly118Ser (rs117678382) by remote tabix.

Called by fetch_data.sh. Each region is written once to DATA/myl7-heart-rate/regions/<name>.tsv (header line + raw
rows of the public file, unmodified); existing files are kept. Any unreachable file is a hard failure.

    python3 analysis/myl7-heart-rate/00_fetch_regions.py
"""
import gzip
import io
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "myl7-heart-rate" / "regions"
TBI = OUT / "tbi"
P38, P19, H = 44139807, 44179406, 500000      # G118S on GRCh38 and GRCh37; half-window


def gwc_url(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz"
            % (lo, lo + 999, acc, acc))


PANUKB = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/"
# name: (url, region, purpose)
REGIONS = {
    # Million Veteran Program (Verma et al. 2024), GWAS Catalog harmonised files (GRCh38)
    "mvp_hr_eur": (gwc_url("GCST90476338"), "7:%d-%d" % (P38 - H, P38 + H), "heart rate, mean, European"),
    "mvp_glu_eur": (gwc_url("GCST90475332"), "7:%d-%d" % (P38 - H, P38 + H), "glucose, European"),
    "mvp_a1c_eur": (gwc_url("GCST90475094"), "7:%d-%d" % (P38 - H, P38 + H), "HbA1c, European"),
    "mvp_hr_afr": (gwc_url("GCST90476337"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "heart rate, mean, African American"),
    "mvp_hr_amr": (gwc_url("GCST90476335"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "heart rate, mean, Hispanic"),
    # MVP rhythm diagnoses (phecodes), European; +/-1 kb around G118S for the single-variant lookups
    "mvp_af_eur": (gwc_url("GCST90475970"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "atrial fibrillation (427.21)"),
    "mvp_afl_eur": (gwc_url("GCST90475967"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "atrial fibrillation and flutter (427.2)"),
    "mvp_sand_eur": (gwc_url("GCST90475980"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "sinoatrial node dysfunction (427.8)"),
    "mvp_pm_eur": (gwc_url("GCST90475960"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "cardiac pacemaker in situ (426.91)"),
    "mvp_pmdev_eur": (gwc_url("GCST90475959"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "cardiac pacemaker or device (426.9)"),
    "mvp_avb_eur": (gwc_url("GCST90475953"), "7:%d-%d" % (P38 - 1000, P38 + 1000), "atrioventricular block (426.2)"),
    # Pan-UK Biobank flat files (GRCh37), European columns used
    "ukb_pulse": (PANUKB + "continuous-102-both_sexes-irnt.tsv.bgz", "7:%d-%d" % (P19 - H, P19 + H), "pulse rate (field 102)"),
    "ukb_glu": (PANUKB + "biomarkers-30740-both_sexes-irnt.tsv.bgz", "7:%d-%d" % (P19 - H, P19 + H), "glucose (field 30740)"),
    "ukb_a1c": (PANUKB + "biomarkers-30750-both_sexes-irnt.tsv.bgz", "7:%d-%d" % (P19 - H, P19 + H), "HbA1c (field 30750)"),
}


def header(url):
    """First line of a bgzipped file (its column names), read from the first 400 kB."""
    req = urllib.request.Request(url, headers={"Range": "bytes=0-400000", "User-Agent": "generic-research-client"})
    for t in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                raw = r.read()
            break
        except Exception as e:  # network errors are retried, then raised
            if t == 4:
                raise
            print(f"WARN header retry {t} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** t)
    line = gzip.GzipFile(fileobj=io.BytesIO(raw)).readline().decode()
    if not line.strip():
        raise RuntimeError("no header in " + url)
    return line.rstrip("\n").lstrip("#")


def tabix(url, region):
    last = ""
    for t in range(6):
        r = subprocess.run(["tabix", url, region], capture_output=True, cwd=TBI)
        if r.returncode == 0:
            return r.stdout.decode()
        last = r.stderr.decode()[:300]
        print(f"WARN tabix retry {t} {url} {region}: {last}", flush=True)
        time.sleep(5 * 2 ** t)
    raise RuntimeError(f"tabix failed {url} {region}: {last}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    TBI.mkdir(parents=True, exist_ok=True)
    for name, (url, region, what) in REGIONS.items():
        dest = OUT / f"{name}.tsv"
        if dest.exists() and dest.stat().st_size > 0:
            print(f"have {dest}")
            continue
        h = header(url)
        body = tabix(url, region)
        if not body.strip():
            raise RuntimeError(f"empty region {region} in {url}")
        tmp = dest.with_suffix(".part")
        tmp.write_text(h + "\n" + body)
        tmp.rename(dest)
        print(f"get  {url} {region} ({what}) -> {dest}: {body.count(chr(10))} rows", flush=True)


if __name__ == "__main__":
    main()
