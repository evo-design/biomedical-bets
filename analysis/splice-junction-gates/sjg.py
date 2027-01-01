"""Shared constants and helpers for the splice-junction-gates analysis.

Coordinates are GRCh38, 1-based. Junctions use Snaptron intron coordinates (first and last intronic base), so a
junction (s, e) on the plus strand has its donor at the last exonic base s - 1 and its acceptor at e + 1."""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "splice-junction-gates"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
OWN = DATA / SLUG
SNAP = OWN / "snaptron"
INTER = OWN / "intermediate"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
COMPS = ["tcgav2", "gtexv2", "srav3h"]
MIN_READS = 2      # a sample is positive at >= 2 junction reads
POWER = 0.9        # well-powered: P(>= 2 reads | junction spliced at the tumour share) >= 0.9

# Loci fetched from Snaptron: name -> (region, strand, query). "contains" returns every junction lying inside the
# region; "start" returns every junction starting at the given position.
LOCI = {
    "RAC1": ("chr7:6391900-6402400", "+", "contains"),
    "TPM1": ("chr15:63043700-63057100", "+", "contains"),
    "SEPTIN9": ("chr17:77492600-77498600", "+", "contains"),
    "EGFR": ("chr7:55019366-55019366", "+", "start"),
    "ERBB2": ("chr17:39717400-39723400", "+", "contains"),
}

# Named junctions (Snaptron intron start, end). Neojunctions from the candidate list; hosts are canonical MANE
# junctions (GENCODE v44) used as the depth reference: share = j / (j + host).
J = {
    # RAC1 (MANE ENST00000348035: ex3 6391924-6392041, ex4 6400126-6400188, ex5 6401868-6402027, ex6 6402316-;
    # RAC1b exon 3b 6398662-6398718 in ENST00000356142)
    "RAC1_nj": ("chr7", 6398678, 6402002),        # donor 16 nt into exon 3b -> acceptor 136 nt into exon 5
    "RAC1_e3_e4": ("chr7", 6392042, 6400125),     # canonical (Rac1)
    "RAC1_e3_e3b": ("chr7", 6392042, 6398661),    # exon 3b inclusion, upstream junction
    "RAC1_e3b_e4": ("chr7", 6398719, 6400125),    # exon 3b inclusion, downstream junction
    "RAC1_e4_e5": ("chr7", 6400189, 6401867),     # host
    "RAC1_e5_e6": ("chr7", 6402028, 6402315),
    # TPM1 (MANE ENST00000403994: ex2 63044027-63044152, ex3 63056985-63057118; alternative exon 63043706-63043831)
    "TPM1_nj": ("chr15", 63048987, 63056984),     # intronic donor -> exon 3 acceptor
    "TPM1_e2_e3": ("chr15", 63044153, 63056984),  # host (MANE exon 2 -> exon 3)
    "TPM1_e2a_e3": ("chr15", 63043832, 63056984), # alternative exon 2 -> exon 3
    # SEPTIN9 (MANE: ex9 77492621-77492716, ex10 77492980-77493076, ex11 77497315-77497366)
    "SEPTIN9_nj": ("chr17", 77492717, 77494135),  # exon 9 donor -> intron 10 acceptor
    "SEPTIN9_e9_e10": ("chr17", 77492717, 77492979),  # host
    # controls
    "EGFRvIII": ("chr7", 55019366, 55155829),     # EGFR exon 1 -> exon 8 (deletion junction; tumour-restricted)
    "EGFR_e1_e2": ("chr7", 55019366, 55142285),   # host
    "d16HER2": ("chr17", 39717481, 39723318),     # ERBB2 exon 16 skip (made by normal tissue)
    "ERBB2_inc1": ("chr17", 39717481, 39719786),  # exon 16 inclusion junctions (host = their mean)
    "ERBB2_inc2": ("chr17", 39719835, 39723318),
}
TARGETS = {  # target -> (locus, host junction(s), label)
    "RAC1_nj": ("RAC1", ["RAC1_e4_e5"], "RAC1"),
    "TPM1_nj": ("TPM1", ["TPM1_e2_e3"], "TPM1"),
    "SEPTIN9_nj": ("SEPTIN9", ["SEPTIN9_e9_e10"], "SEPTIN9"),
    "EGFRvIII": ("EGFR", ["EGFR_e1_e2"], "EGFRvIII"),
    "d16HER2": ("ERBB2", ["ERBB2_inc1", "ERBB2_inc2"], "d16HER2"),
}


def fetch(url, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=1200) as r:
                return r.read().decode()
        except Exception as e:
            if k == tries - 1:
                raise
            print(f"retry {k + 1}: {url[:120]} ({e})", flush=True)
            time.sleep(15 * (k + 1))


def read_junctions(path):
    """Snaptron response (gzipped) -> DataFrame with chrom, start, end, strand, annotated, motifs, samples dict."""
    rows = []
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {k: hdr.index(k) for k in ["chromosome", "start", "end", "strand", "annotated", "left_motif",
                                         "right_motif", "samples"]}
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            sm = {}
            for tok in p[ix["samples"]].split(","):
                if tok:
                    a, b = tok.split(":")
                    sm[int(a)] = int(b)
            rows.append((p[ix["chromosome"]], int(p[ix["start"]]), int(p[ix["end"]]), p[ix["strand"]],
                         int(p[ix["annotated"]]), p[ix["left_motif"]], p[ix["right_motif"]], sm))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "annotated", "lmotif", "rmotif",
                                       "samples"])


def junction_file(comp, locus):
    return SNAP / "junctions" / f"{locus}_{comp}.tsv.gz"


def p_detect(host, share, k=MIN_READS):
    """P(>= k junction reads) given `host` reads of the host junction, if the junction is spliced at `share`
    (Poisson with mean host * share / (1 - share))."""
    from scipy.stats import poisson
    lam = np.asarray(host, float) * share / (1.0 - share)
    return poisson.sf(k - 1, lam)


def write_json(path, d):
    with open(path, "w") as f:
        json.dump(d, f, indent=1, sort_keys=True)
        f.write("\n")


# ---------------------------------------------------------------- per-sample tables (built by 02_tables.py)
EXCLUDE_GTEX = {"Cells - Leukemia cell line (CML)"}   # K562 runs distributed with GTEx v8


def meta(comp):
    return pd.read_parquet(INTER / f"meta_{comp}.parquet")


def wide(comp, locus, junctions, rails):
    """rail_id x junction count matrix (0 where absent) for named junctions (keys of J) or (start, end) tuples."""
    lg = pd.read_parquet(INTER / f"long_{locus}_{comp}.parquet")
    out = pd.DataFrame(index=pd.Index(sorted(rails), name="rail_id"))
    for jn in junctions:
        s, e = (J[jn][1], J[jn][2]) if isinstance(jn, str) else jn
        sub = lg[(lg.start == s) & (lg.end == e)].set_index("rail_id")["count"]
        out[jn if isinstance(jn, str) else f"{s}-{e}"] = sub.reindex(out.index).fillna(0).astype(int).values
    return out


def tcga_one_per_patient(m):
    """Primary tumours (solid and blood-derived) and solid-tissue normals, one sample per patient and kind,
    choosing the lowest barcode (independent of any count). The patient is the first 12 characters of the TCGA
    barcode: the GDC case ID is missing for some samples (52 LAML patients among them), and missing IDs would
    otherwise be treated as one patient. A few primary tumours carry the label 'Primary solid Tumor'."""
    m = m.copy()
    kind = {"Primary Tumor": "tumour", "Primary solid Tumor": "tumour",
            "Primary Blood Derived Cancer - Peripheral Blood": "tumour", "Solid Tissue Normal": "normal"}
    pb = m["barcode"].str[:12]
    if ((m["patient"] != pb) & m["patient"].notna()).any():
        raise SystemExit("TCGA case IDs disagree with the barcode prefix")
    m["patient"] = pb
    m["kind"] = m["sample_type"].map(kind)
    m = m.dropna(subset=["kind"]).sort_values(["patient", "kind", "barcode"])
    m = m.drop_duplicates(["patient", "kind"], keep="first")
    m["type"] = m["project"].str.replace("TCGA-", "", regex=False)
    return m.reset_index(drop=True)


def poisson_ci(k, alpha=0.05):
    from scipy.stats import chi2
    lo = 0.0 if k == 0 else chi2.ppf(alpha / 2, 2 * k) / 2
    hi = chi2.ppf(1 - alpha / 2, 2 * (k + 1)) / 2
    return lo, hi
