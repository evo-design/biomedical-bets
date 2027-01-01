"""Read the NQO2 window (chr6:2,946,087-3,046,087, GRCh38) from ten harmonized GWAS Catalog files.

    python3 00_fetch_rows.py <DL>

Studies are listed in inputs/studies.tsv. For each, DL/rows/<accession>.tsv is written with the eight standard
columns of the harmonized format (chromosome, base_pair_location, effect_allele, other_allele, beta, standard_error,
effect_allele_frequency, p_value). Rows come from a remote tabix query of the harmonized file (retried, since EBI's
server refuses connections at times); the column names are checked against the file's own header. If ROWS_CACHE names
directories holding earlier extractions of the same window (files named <accession>__*.tsv whose rows all lie in the
window), those are used instead. Existing outputs are kept.
"""
import glob
import os
import shutil
import subprocess
import sys
import time
import zlib

DL = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DL, "rows")
os.makedirs(OUT, exist_ok=True)
CHR, START, END = "6", 2946087, 3046087
COLS = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "p_value"]
TABIX = os.environ.get("BB_TABIX") or shutil.which("tabix")
CACHES = [d for d in os.environ.get("ROWS_CACHE", "").split(":") if d]


def url_for(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo}-GCST{lo + 999}/{acc}/harmonised/"
            f"{acc}.h.tsv.gz")


def retry(cmd, what, tries=10):
    for t in range(tries):
        r = subprocess.run(cmd, capture_output=True, cwd=OUT)
        if r.returncode == 0 and r.stdout:
            return r.stdout
        print(f"WARNING {what}: attempt {t + 1} failed: {r.stderr.decode(errors='replace').strip()[:200]}",
              file=sys.stderr)
        time.sleep(20)
    sys.exit(f"{what}: failed {tries} times")


def from_cache(acc):
    for d in CACHES:
        for f in sorted(glob.glob(os.path.join(d, f"{acc}__*.tsv"))):
            rows = [l.rstrip("\n").split("\t") for l in open(f) if l.strip()]
            if rows and rows[0][0] == "chromosome":
                assert rows[0][:8] == COLS, (f, rows[0][:8])
                rows = rows[1:]
            if rows and all(r[0] == CHR and START <= int(r[1]) <= END for r in rows):
                return rows, f
    return None, None


studies = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "inputs", "studies.tsv"))][1:]
for acc, *_ in studies:
    dest = os.path.join(OUT, f"{acc}.tsv")
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        continue
    rows, src = from_cache(acc)
    if rows is None:
        if not TABIX:
            sys.exit(f"{acc}: no cached window and no tabix")
        head = retry(["curl", "-fsS", "-r", "0-65535", "--max-time", "120", url_for(acc)], f"{acc} header")
        hdr = zlib.decompressobj(31).decompress(head).split(b"\n")[0].decode().rstrip("\r").split("\t")
        assert hdr[:8] == COLS, (acc, hdr[:8])
        out = retry([TABIX, url_for(acc), f"{CHR}:{START}-{END}"], f"{acc} rows").decode()
        rows = [l.split("\t") for l in out.splitlines() if l.strip()]
        for tbi in glob.glob(os.path.join(OUT, "*.tbi")):
            os.remove(tbi)
        src = "remote tabix"
    if not rows:
        sys.exit(f"{acc}: no rows in the window")
    with open(dest + ".tmp", "w") as fo:
        fo.write("\t".join(COLS) + "\n")
        for r in rows:
            fo.write("\t".join(r[:8]) + "\n")
    os.replace(dest + ".tmp", dest)
    print(f"{acc}: {len(rows)} rows ({src})")
