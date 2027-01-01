"""Shared paths, junction definitions and helpers for the d16her2-heart analysis.

Coordinates are GRCh38, 1-based. A junction is written as its intron (first and last intronic base), as in Snaptron and
recount3. Exon numbers follow the MANE Select transcript of each gene in GENCODE v44.
"""
import gzip
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "d16her2-heart"
BIG = DATA / SLUG
SNAP = BIG / "snaptron"
XENA = BIG / "xena"
GTEXP = BIG / "gtex_portal"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
HG38 = PUBLIC / "hg38" / "hg38.fa"
UA = {"User-Agent": "biomedical-bets-analysis/0.1"}
GZ = {"method": "gzip", "mtime": 0}   # gzip without a timestamp, so result tables are byte-identical across runs

MIN_INF = 20          # a sample is informative when skip + mean inclusion >= 20 reads
MIN_N = 20            # a group is reported when it has >= 20 informative samples
NBOOT, SEED = 2000, 0

# Heart tissue outside GTEx in Snaptron srav3h: atrial appendage removed at cardiac surgery, regions of non-failing donor
# hearts, and left ventricle from failing or diseased and from non-failing or control hearts. Each sample is classified
# from its submitted attributes by heart_class() below.
HEART_STUDIES = ["ERP009437", "SRP151309", "SRP162743", "SRP186138", "SRP188219", "SRP220466", "SRP136481",
                 "SRP021193", "SRP026208", "SRP041706", "SRP052978", "SRP061888", "SRP163432", "SRP163478",
                 "SRP173647", "SRP185902"]
NONFAILING_TAGS = ["diagnosis;;non-failing", "diagnosis;;control", "disease status;;non-failing",
                   "source_name;;control_heart", "diagnosis;;healthy", "disease;;non-failing", "group;;Control",
                   "condition;;Not Failing", "diagnosis;;CON|", "disease;;-|", "disease;;Healthy"]
DISEASE_WORDS = ["cardiomyopathy", "DCM", "CMP", "ischemic", "Heart Failure", "diagnosis;;HF", "myocarditis"]


def heart_class(study, attrs):
    """Class of one srav3h heart sample, or None when it is excluded (right ventricle, fetal or embryonic heart)."""
    a = attrs + "|"
    if study in ("SRP188219", "SRP220466"):
        return "Living atrial appendage"
    if study == "SRP136481":
        if "heart region;;left atrium|" in a or "heart region;;right atrium|" in a:
            return "Donor atria, non-failing"
        if "heart region;;left ventricle|" in a or "heart region;;interventricular septum|" in a:
            return "Non-failing left ventricle"
        return None
    if study == "SRP185902" and "developmental stage;;adult|" not in a:
        return None
    if study == "SRP163478" and "tissue;;Left Ventricle|" not in a:
        return None
    if study in ("ERP009437", "SRP162743"):
        return "Diseased left ventricle"
    if any(x in a for x in NONFAILING_TAGS):
        return "Non-failing left ventricle"
    if any(x in a for x in DISEASE_WORDS):
        return "Diseased left ventricle"
    raise ValueError(f"unclassified heart sample in {study}: {attrs[:200]}")


# Purified or cultured cell types relevant to heart and vessel wall (srav3h), selected by study title alone, independent
# of their d16HER2 shares
CELLS = {
    "SRP148659": "iPSC cardiomyocytes", "SRP132693": "iPSC cardiomyocytes", "SRP154009": "iPSC cardiomyocytes",
    "SRP100634": "iPSC cardiomyocytes",
    "SRP102952": "Cardiac fibroblasts", "SRP107817": "Cardiac fibroblasts", "SRP100261": "Cardiac fibroblasts",
    "SRP076712": "Endothelial cells", "SRP174940": "Endothelial cells", "SRP078990": "Endothelial cells",
    "SRP167203": "Endothelial cells",
    "SRP142360": "Vascular smooth muscle cells", "SRP109287": "Vascular smooth muscle cells",
    "SRP154294": "Vascular smooth muscle cells",
}
SRA_STUDIES = {**{k: "heart" for k in HEART_STUDIES}, **CELLS}

# Control events (GENCODE v44 MANE exon numbering). Each event: target junction and reference junction(s); the share
# is target / (target + mean(reference)).
CONTROLS = {
    # tumour-specific
    "EGFRvIII": dict(gene="EGFR", chrom="chr7", strand="+", region="chr7:55019017-55211628",
                     target=(55019366, 55155829), ref=[(55019366, 55142285)], kind="tumour-specific",
                     note="EGFR exon 1 to exon 8 (exons 2-7 deleted); reference exon 1 to 2"),
    "METex14": dict(gene="MET", chrom="chr7", strand="+", region="chr7:116672196-116798377",
                    target=(116771655, 116774880), ref=[(116771655, 116771848), (116771990, 116774880)],
                    kind="tumour-specific", note="MET exon 14 skipping (exon 13 to 15)"),
    # normal-tissue variants
    "ERBB4 CYT-2": dict(gene="ERBB4", chrom="chr2", strand="-", region="chr2:211375717-212538802",
                        target=(211387151, 211420440), ref=[(211387993, 211420440), (211387151, 211387944)],
                        kind="normal variant", note="ERBB4 exon 26 skipping (CYT-2 isoform)"),
    "Bcl-xS": dict(gene="BCL2L1", chrom="chr20", strand="-", region="chr20:31664458-31723989",
                   target=(31666087, 31721843), ref=[(31666087, 31721654)], kind="normal variant",
                   note="BCL2L1 proximal exon 2 donor (Bcl-xS) versus distal donor (Bcl-xL)"),
}

# Toil (UCSC Xena) genes: ERBB2, housekeeping genes (Eisenberg and Levanon 2013) and cell-type markers
HOUSEKEEPING = ["C1orf43", "CHMP2A", "EMC7", "GPI", "PSMB2", "PSMB4", "RAB7A", "REEP5", "SNRPD3", "VCP", "VPS29"]
MARKERS = {"cardiomyocyte": ["TNNT2", "MYH7", "MYL2", "NPPA"], "fibroblast": ["DCN", "COL1A2", "LUM"],
           "endothelial": ["PECAM1", "VWF", "CDH5"], "smooth muscle": ["MYH11", "CNN1"],
           "immune": ["PTPRC"], "adipocyte": ["ADIPOQ", "PLIN1"]}


def mane_exons(gene):
    """MANE Select exons of a gene from GENCODE v44, numbered 1..n in transcript order."""
    rows = []
    with gzip.open(GTF, "rt") as f:
        for ln in f:
            if ln.startswith("#") or f'gene_name "{gene}";' not in ln or "MANE_Select" not in ln:
                continue
            p = ln.rstrip("\n").split("\t")
            if p[2] != "exon":
                continue
            n = int(re.search(r'exon_number (\d+)', p[8]).group(1))
            rows.append((n, p[0], int(p[3]), int(p[4]), p[6]))
    ex = pd.DataFrame(rows, columns=["n", "chrom", "start", "end", "strand"]).set_index("n").sort_index()
    if ex.empty:
        raise SystemExit(f"no MANE exons for {gene}")
    return ex


def erbb2_junctions():
    """ERBB2 (+ strand) junctions around exon 16: skip (15-17), inclusion (15-16, 16-17), flanks (14-15, 17-18)."""
    ex = mane_exons("ERBB2")
    assert len(ex) == 27 and (ex.strand == "+").all()
    j = lambda a, b: (int(ex.loc[a, "end"]) + 1, int(ex.loc[b, "start"]) - 1)
    J = {"skip": j(15, 17), "inc1": j(15, 16), "inc2": j(16, 17), "flank1": j(14, 15), "flank2": j(17, 18)}
    assert ex.loc[16, "end"] - ex.loc[16, "start"] + 1 == 48
    return ex, J


def fetch(url, data=None, tries=6, timeout=900):
    """GET (or POST text) with retries and back-off; raises after the last try."""
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={**UA, **({"Content-Type": "text/plain"} if data else {})},
                                         data=data.encode() if data else None)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup: retry, then raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} {url[:120]} ({e})", flush=True)
            time.sleep(10 * (k + 1))


def read_snaptron(path):
    """Snaptron junction response -> dict {(start, end): {rail_id: count}}."""
    out = {}
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        i_s, i_e, i_sm = hdr.index("start"), hdr.index("end"), hdr.index("samples")
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            sm = {}
            for tok in p[i_sm].split(","):
                if tok:
                    a, b = tok.split(":")
                    sm[int(a)] = int(b)
            out[(int(p[i_s]), int(p[i_e]))] = sm
    if not out:
        raise SystemExit(f"no junctions in {path}")
    return out


def read_snaptron_many(paths):
    """Merge several Snaptron responses for disjoint sample sets (chunks of one query)."""
    out = {}
    for p in paths:
        with gzip.open(p, "rt") as f:
            if f.read().count("\n") < 2:
                continue
        for k, v in read_snaptron(p).items():
            out.setdefault(k, {}).update(v)
    if not out:
        raise SystemExit(f"no junctions in {paths}")
    return out


def counts(jx, junction, rails):
    """Per-sample read counts of one junction for a list of rail_ids (0 when absent)."""
    d = jx.get(junction, {})
    return np.array([d.get(r, 0) for r in rails], dtype=float)


def sra_rails():
    """srav3h rail_id -> (study, group, sample_acc, source_name) for the heart and cell-type studies, from the metadata
    rows extracted by 01_fetch_junctions.py. Heart samples are classified by heart_class(); excluded samples are left
    out. Several runs can belong to one biological sample (sample_acc); they are summed downstream."""
    out = {}
    lines = open(SNAP / "srav3h_selected_samples.tsv").read().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    i_r, i_s, i_a, i_t = (hdr.index(k) for k in ("rail_id", "study", "sample_acc", "sample_attributes"))
    for ln in lines[1:]:
        p = ln.split("\t")
        study, attrs = p[i_s], p[i_t]
        grp = heart_class(study, attrs) if study in HEART_STUDIES else CELLS[study]
        if grp is None:
            continue
        src = re.search(r"source_name;;([^|]*)", attrs)
        out[int(p[i_r])] = (study, grp, p[i_a], src.group(1) if src else "")
    missing = set(SRA_STUDIES) - {v[0] for v in out.values()}
    if missing:
        raise SystemExit(f"studies not found in srav3h metadata: {sorted(missing)}")
    return dict(sorted(out.items()))


def boot_median_ci(x, rng):
    x = np.asarray(x, float)
    b = np.median(x[rng.integers(0, len(x), size=(NBOOT, len(x)))], axis=1)
    return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))
