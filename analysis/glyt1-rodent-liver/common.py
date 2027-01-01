"""Shared settings and readers for the glyt1-rodent-liver analysis (paths, gene lists, dataset readers)."""
import gzip
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "glyt1-rodent-liver"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

TARGET = "SLC6A9"
# genes reported alongside the target: the other glycine transporter, erythroid (blood) markers, and a hepatocyte marker
GENES = ["SLC6A9", "SLC6A5", "ALAS2", "SLC4A1", "ALB"]

# ---------------------------------------------------------------- Cardoso-Moreira et al. 2019 (seven-species organ RNA-seq)
CM_FILES = {"human": "Human.RPKM.txt", "macaque": "Rhesus.RPKM.txt", "rabbit": "Rabbit.RPKM.txt",
            "mouse": "Mouse.RPKM.txt", "rat": "Rat.RPKM.txt", "opossum": "Opossum.RPKM.txt"}
E75 = {"mouse": "hs_mmusculus.e75.tsv", "rat": "hs_rnorvegicus.e75.tsv", "macaque": "hs_mmulatta.e75.tsv",
       "rabbit": "hs_ocuniculus.e75.tsv", "opossum": "hs_mdomestica.e75.tsv"}
# adult stages of each species (human: teenager onward; macaque: 3 years onward; rabbit: 12 weeks onward;
# opossum: the two oldest stages, 164 and 194 days)
ADULT = {"human": ["teenager", "youngAdult", "youngMidAge", "olderMidAge", "senior"],
         "macaque": ["P1095", "P3285", "P5475", "P8030"], "rabbit": ["P84", "P186"],
         "mouse": ["P63"], "rat": ["P42", "P112"], "opossum": ["164", "194"]}
CORE = ["human", "macaque", "mouse", "rat"]


def read_cm(species):
    """Gene x sample RPKM table; columns are <Organ>.<stage>.<replicate>."""
    path = IN / "cm" / CM_FILES[species]
    with open(path) as f:
        header = [h.strip('"') for h in f.readline().split()]
    df = pd.read_csv(path, sep=" ", skiprows=1, header=None, index_col=0)
    if df.shape[1] != len(header):
        raise ValueError(f"{path}: {df.shape[1]} value columns but {len(header)} names")
    df.columns = header
    df.index = [str(i).strip('"') for i in df.index]
    return df[~df.index.duplicated(keep=False)]


def stage_of(col):
    parts = col.split(".")
    return parts[0], ".".join(parts[1:-1])


def e75_one2one():
    """Strict human one-to-one orthologs (Ensembl 75) for each species, plus the human ID -> symbol map."""
    o2o, sym = {}, None
    for sp, fn in E75.items():
        t = pd.read_csv(IN / "orthologs_e75" / fn, sep="\t", dtype=str)
        t.columns = ["hs", "symbol", "other", "type", "pid"]
        if sym is None:
            sym = t.drop_duplicates("hs").set_index("hs")["symbol"]
        t = t[t["type"] == "ortholog_one2one"].drop_duplicates(["hs", "other"])
        t = t[~t["hs"].duplicated(keep=False) & ~t["other"].duplicated(keep=False)]
        o2o[sp] = t.set_index("hs")["other"]
    return o2o, sym


# ---------------------------------------------------------------- GTEx v8, Tabula Muris Senis bulk, rat BodyMap
GTEX_GCT = IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
GTEX_ATTR = IN / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
TMS_COUNTS = IN / "tms_bulk" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
TMS_META = IN / "tms_bulk" / "GSE132040_MACA_Bulk_metadata.csv.gz"
GENCODE_M = IN / "ref" / "gencode.vM19.annotation.gtf.gz"
MGI_HOM = IN / "mgi" / "HOM_MouseHumanSequence.rpt.gz"


def read_gtex(tissues):
    """GTEx v8 gene TPM for the samples of the given tissues (SMTSD); returns (Name x samples, sample -> tissue)."""
    attr = pd.read_csv(GTEX_ATTR, sep="\t", usecols=["SAMPID", "SMTSD"])
    s2t = attr.set_index("SAMPID")["SMTSD"]
    with gzip.open(GTEX_GCT, "rt") as f:
        f.readline(); f.readline()
        hdr = f.readline().rstrip("\n").split("\t")
    keep = [c for c in hdr[2:] if s2t.get(c) in tissues]
    g = pd.read_csv(GTEX_GCT, sep="\t", skiprows=2, usecols=["Name", "Description"] + keep,
                    dtype={c: np.float32 for c in keep})
    g["Name"] = g["Name"].str.replace(r"\.\d+$", "", regex=True)
    return g, s2t[keep]


TPM_BIOTYPES = {"protein_coding", "lincRNA", "antisense"}


def mouse_union_lengths():
    """Union-of-exon length (nt) per gene_name in GENCODE vM19 (the annotation the TMS bulk counts were made with),
    over transcripts other than retained-intron and readthrough transcripts, as in the GTEx collapsed gene model;
    restricted to protein-coding, lincRNA, and antisense genes, so that abundant short non-coding RNAs in the counts
    do not dominate the TPM denominator."""
    ex, btype = {}, {}
    with gzip.open(GENCODE_M, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "exon":
                continue
            a = p[8]
            name = re.search(r'gene_name "([^"]+)"', a).group(1)
            btype[name] = re.search(r'gene_type "([^"]+)"', a).group(1)
            if re.search(r'transcript_type "retained_intron"', a) or "readthrough_transcript" in a:
                continue
            ex.setdefault(name, []).append((int(p[3]), int(p[4])))
    out = {}
    for name, iv in ex.items():
        if btype[name] not in TPM_BIOTYPES:
            continue
        iv.sort()
        tot, (cs, ce) = 0, iv[0]
        for s, e in iv[1:]:
            if s > ce:
                tot += ce - cs + 1
                cs, ce = s, e
            else:
                ce = max(ce, e)
        out[name] = tot + ce - cs + 1
    return pd.Series(out)


TMS_MIN_COUNTS = 1_000_000   # failed TMS bulk libraries (a liver with 22 counts, a marrow with 104) are dropped


def read_tms_tpm(organ, min_age_months=3):
    """TMS bulk TPM (union-exon lengths) for one organ, samples aged >= min_age_months with at least TMS_MIN_COUNTS
    gene counts (failed libraries excluded); also raw counts per million."""
    meta = pd.read_csv(TMS_META)
    meta["organ"] = meta["source name"].astype(str).str.replace(r"_\d+$", "", regex=True)
    meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
    cnt = pd.read_csv(TMS_COUNTS, index_col=0)
    cnt.columns = [c.replace(".gencode.vM19", "") for c in cnt.columns]
    cnt = cnt[~cnt.index.str.startswith("__")]
    ss = meta[(meta.organ == organ) & (meta.age >= min_age_months)]["Sample name"].astype(str)
    ss = [s for s in ss if s in cnt.columns]
    lib = cnt[ss].sum(axis=0)
    low = lib[lib < TMS_MIN_COUNTS]
    for s, v in low.items():
        print(f"TMS {organ}: dropping library {s} with {int(v)} counts (< {TMS_MIN_COUNTS:,})", flush=True)
    ss = [s for s in ss if lib[s] >= TMS_MIN_COUNTS]
    cnt = cnt[ss]
    glen = mouse_union_lengths()
    ok = [g for g in cnt.index if g in glen.index]
    c = cnt.loc[ok]
    rpk = c.div(glen[ok].values / 1000.0, axis=0)
    tpm = rpk / rpk.sum(axis=0) * 1e6
    cpm = cnt / cnt.sum(axis=0) * 1e6
    return tpm, cpm, meta.set_index("Sample name").loc[ss]


def read_ratbodymap(organ_code, min_age_weeks=6):
    """Rat BodyMap (GSE53960) per-sample FPKM for one organ (Hrt, Lvr, ...), animals aged >= min_age_weeks."""
    cols = {}
    for fp in sorted((IN / "ratbodymap").glob("*.txt.gz")):
        m = re.search(r"SEQC_([A-Za-z]+)_([MF])_(\d+)_(\d+)", fp.name)
        if m.group(1) != organ_code or int(m.group(3)) < min_age_weeks:
            continue
        d = pd.read_csv(fp, sep="\t")
        d.columns = ["sym", "fpkm"]
        cols[fp.name.split(".")[0]] = d.groupby("sym")["fpkm"].sum()
    if not cols:
        raise FileNotFoundError(f"no rat BodyMap files for {organ_code}")
    return pd.DataFrame(cols).fillna(0)


def mgi_pairs():
    """Human-mouse one-to-one symbol pairs from the MGI homology report."""
    hom = pd.read_csv(MGI_HOM, sep="\t", dtype=str)
    hs = hom[hom["NCBI Taxon ID"] == "9606"][["DB Class Key", "Symbol"]]
    mm = hom[hom["NCBI Taxon ID"] == "10090"][["DB Class Key", "Symbol"]]
    hs = hs[~hs["DB Class Key"].duplicated(keep=False)]
    mm = mm[~mm["DB Class Key"].duplicated(keep=False)]
    pair = hs.merge(mm, on="DB Class Key", suffixes=("_hs", "_mm"))
    return pair[~pair["Symbol_hs"].duplicated(keep=False) & ~pair["Symbol_mm"].duplicated(keep=False)]


def renorm(mat):
    """Rescale each column to sum to one million over the rows given (a common one-to-one gene universe)."""
    return mat / mat.sum(axis=0) * 1e6


def log2r(a, b):
    """log2 ratio with a pseudocount of 1, as used throughout."""
    return float(np.log2((a + 1.0) / (b + 1.0)))


# ---------------------------------------------------------------- single-cell h5ad (CELLxGENE)
def _dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def _obs_col(obs, name):
    g = obs[name]
    if isinstance(g, h5py.Group) and "categories" in g:
        return _dec(g["categories"][:])[g["codes"][:]]
    return _dec(g[:])


def sc_gene_counts(path, symbols, obs_cols, row_mask_fn=None, chunk=50000):
    """Raw counts of `symbols` and total counts per cell from an h5ad (raw.X if present), with selected obs columns.

    row_mask_fn(obs_dict) -> boolean array selects cells before reading the matrix (None keeps all cells).
    Returns a DataFrame with one row per kept cell: obs columns, 'total', and one count column per symbol found.
    """
    with h5py.File(path, "r") as f:
        obs = {c: _obs_col(f["obs"], c) for c in obs_cols}
        grp = f["raw"] if "raw" in f else f
        var = grp["var"]
        names = _obs_col(var, "feature_name") if "feature_name" in var else _dec(var[var.attrs["_index"]][:])
        col = {}
        for s in symbols:
            hit = np.where(names == s)[0]
            if len(hit):
                col[s] = int(hit[0])
        X = grp["X"]
        enc = X.attrs.get("encoding-type", b"")
        enc = enc.decode() if isinstance(enc, bytes) else enc
        if "csr" not in enc:
            raise ValueError(f"{path}: expected a CSR matrix, found {enc}")
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        keep = np.ones(n, bool) if row_mask_fn is None else np.asarray(row_mask_fn(obs), bool)
        rows = np.where(keep)[0]
        if len(rows) == 0:
            raise ValueError(f"{path}: no cells selected")
        tot = np.zeros(len(rows), np.float64)
        gc = np.zeros((len(rows), len(col)), np.float64)
        targets = np.array(list(col.values()))
        # read contiguous runs of selected rows in chunks
        pos = 0
        breaks = np.where(np.diff(rows) != 1)[0] + 1
        for run in np.split(rows, breaks):
            for s in range(0, len(run), chunk):
                r = run[s:s + chunk]
                a, b = indptr[r[0]], indptr[r[-1] + 1]
                data = X["data"][a:b].astype(np.float64)
                ind = X["indices"][a:b]
                lens = np.diff(indptr[r[0]:r[-1] + 2])
                rid = np.repeat(np.arange(len(r)), lens)
                tot[pos:pos + len(r)] = np.bincount(rid, weights=data, minlength=len(r))
                for j, t in enumerate(targets):
                    m = ind == t
                    gc[pos:pos + len(r), j] = np.bincount(rid[m], weights=data[m], minlength=len(r))
                pos += len(r)
    out = pd.DataFrame({c: v[rows] for c, v in obs.items()})
    out["total"] = tot
    for j, s in enumerate(col):
        out[s] = gc[:, j]
    return out


def sc_summarise(df, symbols, by):
    """Per group: number of cells, mean counts per 10,000 (CP10K) and fraction of cells with at least one count."""
    rows = []
    for key, d in df.groupby(by, observed=True):
        key = key if isinstance(key, tuple) else (key,)
        rec = dict(zip(by, key))
        rec["n_cells"] = len(d)
        rec["median_total"] = float(d["total"].median())
        for s in symbols:
            if s not in d.columns:
                continue
            cp = d[s] / d["total"] * 1e4
            rec[f"{s}_cp10k"] = float(cp.mean())
            rec[f"{s}_sum"] = float(d[s].sum())
            rec[f"{s}_frac"] = float((d[s] > 0).mean())
        rows.append(rec)
    return pd.DataFrame(rows)
