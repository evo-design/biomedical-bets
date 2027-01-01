"""Shared paths and helpers for the rhineland-pi-loci analysis.

The EBI reader fetches single tabix windows of GWAS Catalog harmonised summary statistics over HTTPS, one request at a
time with a pause between requests, and caches every index and byte range under DATA/rhineland-pi-loci/ebi/, together
with a marker for every file that answered 404 (no harmonised index), so that a second run makes no network requests.
Cache keys use the http:// form of the URL, as in the first retrieval. It stops at the first refusal rather than
retrying.
"""
import gzip
import hashlib
import struct
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "rhineland-pi-loci"
D = DATA / SLUG
OT = D / "ot"                       # Open Targets Platform 26.12 parquet outputs
GC = D / "gwas_catalog"             # GWAS Catalog release 2026-12-08
REG = D / "regions"                 # UCSC segmental duplications, ENCODE blacklist, RepeatMasker, Umap k100
VEP = D / "vep"                     # cached Ensembl VEP REST responses
GNOMAD = D / "gnomad"               # cached gnomAD browser API filter status of the low-frequency leads
EBI = D / "ebi"                     # cached tabix indexes and byte ranges of harmonised summary statistics
WORK = D / "work"                   # large intermediates
RES = HERE / "results"              # small result tables (tracked)
for p in (WORK, RES, VEP, GNOMAD, EBI / "ranges", EBI / "tbi"):
    p.mkdir(parents=True, exist_ok=True)

LANDSTRA_PMID = "42069741"
STUDY_PMIDS = {"42069741": "Landstra 2026 (Rhineland, EPIC-Potsdam)", "35668104": "Cadby 2022 (Busselton)",
               "37907536": "Ottensmann 2023 (FINRISK)", "34503513": "Harshfield 2021 (PROMIS, INTERVAL)"}


def studies():
    """GWAS Catalog study table (release 2026-12-08): accession, PubMed ID, trait, initial n, summary-statistics URL."""
    p = WORK / "gc_studies.tsv"
    if not p.exists():
        s = pd.read_csv(GC / "gwas-catalog-download-studies-v1.0.3.1.tsv", sep="\t", dtype=str,
                        usecols=["PUBMED ID", "FIRST AUTHOR", "STUDY ACCESSION", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE",
                                 "SUMMARY STATS LOCATION"])
        s.columns = ["pmid", "author", "trait", "sample", "accession", "sumstats_location"]
        s = s[s.pmid.isin(["42069741", "36635386", "37277652", "42426908"])].sort_values("accession")
        s.to_csv(p, sep="\t", index=False)
    s = pd.read_csv(p, sep="\t", dtype=str)
    s["n"] = s["sample"].str.extract(r"^([\d,]+)")[0].str.replace(",", "").astype(float)
    return s


# ------------------------------------------------------------------------------------------------ EBI tabix reader
PAUSE = 0.6
UA = {"User-Agent": "generic-research-client/1.0 (tabix-range-reader)"}
_last = [0.0]
NREQ = [0]


class EbiDown(RuntimeError):
    pass


class NotFound(RuntimeError):
    pass


def _get(url, rng=None):
    key = hashlib.sha1(f"{url}|{rng}".encode()).hexdigest()
    cp = EBI / "ranges" / key
    if cp.exists():
        return cp.read_bytes()
    nf = EBI / "ranges" / (key + ".404")
    if nf.exists():
        raise NotFound(url)
    wait = PAUSE - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    h = dict(UA)
    if rng:
        h["Range"] = f"bytes={rng[0]}-{rng[1]}"
    NREQ[0] += 1
    try:
        with urllib.request.urlopen(urllib.request.Request(url.replace("http://", "https://", 1), headers=h),
                                    timeout=90) as r:
            data = r.read()
    except urllib.error.HTTPError as e:
        _last[0] = time.time()
        if e.code == 404:
            nf.write_text(url + "\n")
            raise NotFound(url)
        raise EbiDown(f"HTTP {e.code} {url}")
    except Exception as e:  # refused or timed out: stop, no retry
        _last[0] = time.time()
        raise EbiDown(f"{e} {url}")
    _last[0] = time.time()
    cp.write_bytes(data)
    return data


def harm_url(loc, acc):
    return f"{loc.rstrip('/').replace('https://', 'http://')}/harmonised/{acc}.h.tsv.gz"


def get_tbi(url, acc):
    p = EBI / "tbi" / f"{acc}.h.tsv.gz.tbi"
    if p.exists() and p.stat().st_size > 0:
        return p
    data = _get(url + ".tbi")
    p.write_bytes(data)
    return p


def parse_tbi(path):
    b = gzip.decompress(Path(path).read_bytes())
    if b[:4] != b"TBI\x01":
        raise RuntimeError(f"bad tbi magic {path}")
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack("<8i", b[4:36])
    names = b[36:36 + l_nm].split(b"\x00")[:n_ref]
    o = 36 + l_nm
    lin = {}
    for i in range(n_ref):
        n_bin, = struct.unpack("<i", b[o:o + 4]); o += 4
        for _ in range(n_bin):
            _bin, n_chunk = struct.unpack("<Ii", b[o:o + 8]); o += 8 + 16 * n_chunk
        n_intv, = struct.unpack("<i", b[o:o + 4]); o += 4
        lin[names[i].decode()] = struct.unpack(f"<{n_intv}Q", b[o:o + 8 * n_intv]); o += 8 * n_intv
    return lin, skip


def header(url):
    raw = _get(url, (0, 65535))
    line = zlib.decompressobj(31).decompress(raw).split(b"\n")[0].decode()
    return line.lstrip("#").split("\t")


def _bgzf_blocks(buf):
    o = 0
    while o + 18 <= len(buf):
        if buf[o:o + 4] != b"\x1f\x8b\x08\x04":
            raise RuntimeError("not at BGZF block boundary")
        xlen, = struct.unpack("<H", buf[o + 10:o + 12])
        bsize = None
        x = o + 12
        while x < o + 12 + xlen:
            si1, si2, slen = buf[x], buf[x + 1], struct.unpack("<H", buf[x + 2:x + 4])[0]
            if si1 == 66 and si2 == 67:
                bsize, = struct.unpack("<H", buf[x + 4:x + 6])
            x += 4 + slen
        total = bsize + 1
        if o + total > len(buf):
            return
        yield zlib.decompress(buf[o + 12 + xlen:o + total - 8], -15)
        o += total


def fetch_positions(url, tbi_path, positions, chrcol, poscol):
    """Rows of a bgzipped, tabix-indexed file at exact (chrom, pos) positions."""
    lin, _skip = parse_tbi(tbi_path)
    out = {k: [] for k in positions}
    bywin = {}
    for c, p in positions:
        cc = c if c in lin else ("chr" + c if "chr" + c in lin else None)
        if cc is None:
            continue
        bywin.setdefault((cc, (p - 1) >> 14), []).append((c, p))
    for (cc, w), plist in sorted(bywin.items()):
        L = lin[cc]
        if w >= len(L):
            continue
        voff = L[w]
        coff, uoff = voff >> 16, voff & 0xFFFF
        want = max(p for _, p in plist)
        span = 65535
        for attempt in range(3):
            buf = _get(url, (coff, coff + span))
            text = b"".join(_bgzf_blocks(buf))[uoff:]
            lines = text.split(b"\n")
            done = False
            recs = []
            for ln in lines[:-1]:
                f = ln.decode().split("\t")
                if f[chrcol] not in (cc, cc.replace("chr", "")):
                    done = True
                    break
                q = int(f[poscol])
                if q > want:
                    done = True
                    break
                recs.append(f)
            if done:
                break
            span *= 4
        else:
            raise RuntimeError(f"window not covered after 3 reads {url} {cc}:{want}")
        for c, p in plist:
            out[(c, p)] = [f for f in recs if int(f[poscol]) == p]
    return out


def read_rows(acc, loc, variants):
    """Harmonised rows for a study at the positions of the given variant IDs (chr_pos_ref_alt). Returns a DataFrame of
    raw fields keyed by accession; raises NotFound when the study has no harmonised index."""
    pos = sorted({(v.split("_")[0], int(v.split("_")[1])) for v in variants})
    url = harm_url(loc, acc)
    tbi = get_tbi(url, acc)
    hdr = header(url)
    chrcol = hdr.index("hm_chrom") if "hm_chrom" in hdr else hdr.index("chromosome")
    poscol = hdr.index("hm_pos") if "hm_pos" in hdr else hdr.index("base_pair_location")
    res = fetch_positions(url, tbi, pos, chrcol, poscol)
    rows = []
    for (c, p), recs in res.items():
        for f in recs:
            rows.append(dict(acc=acc, **dict(zip(hdr, f))))
    return pd.DataFrame(rows)


def alt_stats(df, v):
    """Beta, SE, alt-allele frequency and p for variant v (chr_pos_ref_alt), aligned to the alt allele, per accession."""
    c, p, ref, a = v.split("_")
    if df is None or len(df) == 0:
        return {}
    ccol = "chromosome" if "chromosome" in df.columns else "hm_chrom"
    pcol = "base_pair_location" if "base_pair_location" in df.columns else "hm_pos"
    sub = df[(df[ccol].astype(str) == c) & (df[pcol].astype(str) == p)]
    out = {}
    for _, r in sub.iterrows():
        ea = str(r.get("effect_allele", r.get("hm_effect_allele"))).upper()
        oa = str(r.get("other_allele", r.get("hm_other_allele"))).upper()
        b = float(r.get("beta", r.get("hm_beta")))
        se = float(r["standard_error"])
        f = r.get("effect_allele_frequency", r.get("hm_effect_allele_frequency"))
        f = float(f) if f not in (None, "", "NA") and pd.notna(f) else np.nan
        pv = float(r["p_value"])
        if ea == a and oa == ref:
            out[r["acc"]] = (b, se, f, pv)
        elif ea == ref and oa == a:
            out[r["acc"]] = (-b, se, 1 - f, pv)
    return out


def write_tsv(df, name, **kw):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g", **kw)
