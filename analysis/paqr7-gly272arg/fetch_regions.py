"""Fetch the small inputs of the paqr7-gly272arg analysis (called by fetch_data.sh).

  supplement  Scherer et al. 2025 (Nature Genetics) Supplementary Tables (MOESM4, xlsx) from the publisher
  tabix       GWAS Catalog harmonized summary statistics with a tabix index (CLSA, Knight ADRC), one region each,
              read with `tabix` over plain HTTP with the header line added; a local directory of larger regional
              extracts ({acc}.h.tsv.gz.tsv) may be given as SEED and is filtered to the same region instead
  stream      GeneRISK (Ottensmann et al. 2023) files without a tabix index, streamed and filtered to the region
  metsim      METSIM PheWeb variant record (JSON) for 1:25863026-C-T (rs6689014)
  ensembl     Ensembl GRCh37 REST record of rs6689014 (its GRCh37 position, for the window of an older burden test)

Existing files are kept, so a second run makes no network calls. Usage: python3 fetch_regions.py <data_dir> [SEED]
"""
import json
import subprocess
import sys
import time
import urllib.request
import zlib
from pathlib import Path

D = Path(sys.argv[1])
SEED = Path(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] else None
GC = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
SUPP = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-024-01965-7/MediaObjects/"
        "41588_2024_1965_MOESM4_ESM.xlsx")
UA = {"User-Agent": "generic-research-client/1.0"}
REGION = ("1", 25855000, 25880000)
TABIX = ["GCST90200067", "GCST90200332", "GCST90200037", "GCST90200039", "GCST90200077", "GCST90200080",
         "GCST90199649", "GCST90200028", "GCST90199831", "GCST90615992"]
STREAM = ["GCST90277362", "GCST90277359"]
RSIDS = {"rs6689014", "rs140408744"}


def acc_dir(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return f"{GC}/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}"


def http(url, rng=None):
    h = dict(UA)
    if rng:
        h["Range"] = f"bytes={rng[0]}-{rng[1]}"
    time.sleep(1.0)
    with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=120) as r:
        return r.read()


def region_file(acc):
    c, lo, hi = REGION
    out = D / "sumstats" / f"{acc}_{c}_{lo}_{hi}.tsv"
    if out.exists() and out.stat().st_size > 0:
        print("have", out)
        return
    seed = SEED / f"{acc}.h.tsv.gz.tsv" if SEED else None
    if seed is not None and seed.exists():
        lines = open(seed).read().split("\n")
        head, rows = lines[0], [ln for ln in lines[1:] if ln]
        ix = head.split("\t")
        ci, pi = ix.index("chromosome"), ix.index("base_pair_location")
        pos = [int(r.split("\t")[pi]) for r in rows]
        if min(pos) > lo or max(pos) < hi:
            raise RuntimeError(f"seed {seed} does not cover {c}:{lo}-{hi}")
        keep = [r for r, p in zip(rows, pos) if r.split("\t")[ci] == c and lo <= p <= hi]
        src = "seeded"
    else:
        url = acc_dir(acc) + f"/harmonised/{acc}.h.tsv.gz"
        head = zlib.decompressobj(31).decompress(http(url, (0, 65535))).split(b"\n")[0].decode().lstrip("#")
        res = subprocess.run(["tabix", url, f"{c}:{lo}-{hi}"], capture_output=True, text=True, check=True,
                             cwd=out.parent)
        keep = [ln for ln in res.stdout.split("\n") if ln]
        src = "fetched"
    if not keep:
        raise RuntimeError(f"no rows for {acc} in {c}:{lo}-{hi}")
    out.write_text(head + "\n" + "\n".join(keep) + "\n")
    print(src, out, len(keep), "rows")


def stream(acc):
    out = D / "indep" / f"{acc}.region.tsv"
    if out.exists() and sum(1 for _ in open(out)) > 1:
        print("have", out)
        return
    tc, lo, hi = REGION
    r = urllib.request.urlopen(urllib.request.Request(acc_dir(acc) + f"/{acc}.tsv.gz", headers=UA), timeout=120)
    dec, buf, header, kept, seen, after, done = zlib.decompressobj(31), b"", None, [], False, 0, False
    while not done:
        chunk = r.read(1 << 20)
        if not chunk:
            break
        data = dec.decompress(chunk)
        while dec.unused_data:
            rest = dec.unused_data
            dec = zlib.decompressobj(31)
            data += dec.decompress(rest)
        buf += data
        lines = buf.split(b"\n")
        buf = lines.pop()
        for ln in lines:
            s = ln.decode(errors="replace")
            if header is None:
                header = s.split("\t")
                ix = {h: i for i, h in enumerate(header)}
                continue
            f = s.split("\t")
            c, p, rid = f[ix["chromosome"]], f[ix["base_pair_location"]], f[ix["rsid"]]
            if rid in RSIDS:
                kept.append(s)
            if c == tc:
                seen, after = True, 0
                if lo <= int(float(p)) <= hi and rid not in RSIDS:
                    kept.append(s)
            elif seen:
                after += 1
                if after >= 200000:
                    done = True
                    break
    r.close()
    if not kept:
        raise RuntimeError(f"zero rows kept for {acc}")
    out.write_text("\t".join(header) + "\n" + "\n".join(kept) + "\n")
    print("streamed", out, len(kept), "rows")


def main():
    for sub in ("supp", "sumstats", "indep", "metsim", "ensembl"):
        (D / sub).mkdir(parents=True, exist_ok=True)
    x = D / "supp" / "41588_2024_1965_MOESM4_ESM.xlsx"
    if not x.exists():
        x.write_bytes(http(SUPP))
        print("fetched", x)
    for acc in TABIX:
        region_file(acc)
    for acc in STREAM:
        stream(acc)
    m = D / "metsim" / "metsim_1_25863026_C_T.json"
    if not m.exists():
        d = json.loads(http("https://pheweb.org/metsim-metab/api/variant/1:25863026-C-T"))
        if not d.get("phenos"):
            raise RuntimeError("empty METSIM record")
        m.write_text(json.dumps(d))
        print("fetched", m)
    else:
        print("have", m)
    e = D / "ensembl" / "rs6689014_grch37.json"
    if not e.exists():
        d = json.loads(http("https://grch37.rest.ensembl.org/variation/human/rs6689014?content-type=application/json"))
        if not d.get("mappings"):
            raise RuntimeError("empty Ensembl record")
        e.write_text(json.dumps(d))
        print("fetched", e)
    else:
        print("have", e)


if __name__ == "__main__":
    main()
