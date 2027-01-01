"""Shared paths, coordinates and helpers for the the1c-slc13a3 analysis.

Junction coordinates are Snaptron intron coordinates (GRCh38, 1-based, first and last intronic base). Compilations:
tcgav2 (TCGA), gtexv2 (GTEx v8) and srav3h (SRA human), all aligned by recount3 (STAR)."""
import gzip
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "the1c-slc13a3"
BIG = DATA / SLUG                 # downloads and cached API responses (not in the repository)
SNAP = BIG / "snaptron"           # Snaptron sample metadata and cached junction responses
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
COMPS = ["tcgav2", "gtexv2", "srav3h"]

# Target junction: THE1C exon in SLC13A3 intron 10 -> SLC13A3 exon 11 (minus strand). On the minus strand the
# intron start (lower coordinate) is the acceptor side (exon 11) and the intron end is the donor side (THE1C exon).
CHROM, J_START, J_END, STRAND = "chr20", 46566391, 46571015, "-"
THE1C = ("chr20", 46570897, 46571269, "-")         # UCSC RepeatMasker THE1C (1-based), ERVL-MaLR LTR
SLC13A3_MANE = "ENST00000279027"                    # GENCODE v44 MANE Select transcript of SLC13A3
MIN_POS_READS = 5      # positive: >= 5 junction reads ...
MIN_POS_SHARE = 0.05   # ... and share >= 0.05
MIN_DET_READS = 2      # detected: >= 2 junction reads
MIN_INFORMATIVE = 20   # SRA sample informative: >= 20 reads on the reference MLANA or PMEL junction
MARKER_GENES = ["MLANA", "PMEL"]   # melanocyte-lineage depth references (top annotated junction in TCGA melanoma)


def fetch(url, tries=6, timeout=900):
    """GET with retries and back-off; raises after the last try."""
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup: retry, then raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} {url[:150]} ({e})", flush=True)
            time.sleep(15 * (k + 1))


def cached(name, url):
    """Fetch a Snaptron query into a gzipped cache file under SNAP/junctions/ unless present; return the text."""
    path = SNAP / "junctions" / f"{name}.tsv.gz"
    if path.exists():
        with gzip.open(path, "rt") as f:
            return f.read()
    txt = fetch(url)
    if not txt.startswith("DataSource"):
        raise RuntimeError(f"unexpected Snaptron response for {url[:200]}: {txt[:200]!r}")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    with gzip.open(tmp, "wt") as f:
        f.write(txt)
    tmp.rename(path)
    time.sleep(1.0)   # be gentle with the public API
    return txt


def query(comp, region, extra=""):
    """Snaptron junction query URL for a region (chr:start-end or a gene symbol)."""
    return f"{BASE}/{comp}/snaptron?regions={region}{extra}"


def parse_snaptron(txt):
    """Snaptron junction response -> DataFrame with a samples dict {rail_id: reads}."""
    lines = txt.rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    ix = {k: hdr.index(k) for k in ["chromosome", "start", "end", "strand", "annotated", "samples"]}
    rows = []
    for ln in lines[1:]:
        p = ln.split("\t")
        sm = {}
        for tok in p[ix["samples"]].split(","):
            if tok:
                a, b = tok.split(":")
                sm[int(a)] = sm.get(int(a), 0) + int(b)
        rows.append((p[ix["chromosome"]], int(p[ix["start"]]), int(p[ix["end"]]), p[ix["strand"]],
                     int(p[ix["annotated"]]), sm))
    if not rows:
        print("WARNING: empty Snaptron response", flush=True)
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "annotated", "samples"])


def per_sample(rows):
    """Sum reads per rail_id over the junction rows given; returns a float Series indexed by rail_id."""
    acc = {}
    for sm in rows["samples"]:
        for r, c in sm.items():
            acc[r] = acc.get(r, 0) + c
    return pd.Series(acc, dtype=float)


def junction_table(comp):
    """Per-sample reads of the target junction and acceptor-side and donor-side totals (every sample with reads on
    either splice site), and share = reads / max(acceptor total, donor total)."""
    reg = parse_snaptron(cached(f"{comp}_region", query(comp, f"{CHROM}:{J_START}-{J_END}")))
    t = reg[(reg.start == J_START) & (reg.end == J_END) & (reg.strand == STRAND)]
    if len(t) != 1:
        raise RuntimeError(f"{comp}: {len(t)} rows for the target junction")
    st = parse_snaptron(cached(f"{comp}_acceptor", query(comp, f"{CHROM}:{J_START}-{J_START}")))
    en = parse_snaptron(cached(f"{comp}_donor", query(comp, f"{CHROM}:{J_END}-{J_END}")))
    cnt = per_sample(t)
    acc = per_sample(st[(st.start == J_START) & (st.strand == STRAND)])
    don = per_sample(en[(en.end == J_END) & (en.strand == STRAND)])
    df = pd.concat([cnt.rename("reads"), acc.rename("acceptor_total"), don.rename("donor_total")], axis=1).fillna(0)
    df["share"] = df["reads"] / df[["acceptor_total", "donor_total"]].max(axis=1).replace(0, np.nan)
    df.index.name = "rail_id"
    return df.sort_index()


def call(df):
    """Add detected / positive columns to a table with reads and share (missing reads = 0)."""
    df = df.copy()
    df["reads"] = df["reads"].fillna(0)
    df["detected"] = df["reads"] >= MIN_DET_READS
    df["positive"] = (df["reads"] >= MIN_POS_READS) & (df["share"].fillna(0) >= MIN_POS_SHARE)
    return df


def marker_junction(gene):
    """The annotated junction of `gene` with the most reads summed over TCGA melanoma tumour samples."""
    meta = tcga_meta()
    rails = set(meta.index[(meta.project == "SKCM") & meta.tumour])
    g = parse_snaptron(cached(f"tcgav2_gene_{gene}", query("tcgav2", gene, "&rfilter=annotated:1")))
    g["skcm_reads"] = [sum(v for r, v in sm.items() if r in rails) for sm in g["samples"]]
    g = g.sort_values(["skcm_reads", "start", "end"], ascending=[False, True, True])
    top = g.iloc[0]
    return top.chrom, int(top.start), int(top.end), top.strand


def marker_reads(comp, gene):
    """Per-sample reads on the reference junction of a marker gene in a compilation."""
    c, s, e, strand = marker_junction(gene)
    q = parse_snaptron(cached(f"{comp}_{gene}_junction", query(comp, f"{c}:{s}-{e}")))
    q = q[(q.start == s) & (q.end == e) & (q.strand == strand)]
    if len(q) != 1:
        raise RuntimeError(f"{comp}: {len(q)} rows for the {gene} reference junction")
    return per_sample(q)


def tcga_meta():
    m = pd.read_csv(SNAP / "tcgav2_samples.tsv", sep="\t", dtype=str, low_memory=False,
                    usecols=["rail_id", "gdc_cases.project.project_id", "gdc_cases.samples.sample_type",
                             "gdc_cases.submitter_id"])
    m["rail_id"] = m["rail_id"].astype(int)
    m["project"] = m["gdc_cases.project.project_id"].str.replace("TCGA-", "", regex=False)
    m["stype"] = m["gdc_cases.samples.sample_type"].fillna("")
    m["case"] = m["gdc_cases.submitter_id"]
    m["normal"] = m["stype"].str.contains("Normal", case=False)
    m["tumour"] = ~m["normal"]
    return m.set_index("rail_id")[["project", "stype", "case", "normal", "tumour"]].sort_index()


def gtex_meta():
    m = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", dtype=str, low_memory=False,
                    usecols=["rail_id", "SAMPID", "SMTSD"])
    m["rail_id"] = m["rail_id"].astype(int)
    return m.set_index("rail_id").sort_index()


def wilson(k, n, z=1.959963984540054):
    """Wilson 95% interval for k of n."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))
