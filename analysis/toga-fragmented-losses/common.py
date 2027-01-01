"""Shared helpers for analysis/toga-fragmented-losses: paths and the TOGA gene-class matrix."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "toga-fragmented-losses"
DL = DATA / SLUG
TOGA = DL / "toga"
RES = HERE / "results"
CLASSES = ["I", "PI", "UL", "L", "M", "PM", "PG"]
CODE = {c: i for i, c in enumerate(CLASSES)}
BINS = [0, 5e4, 5e5, 5e6, np.inf]
BIN_LABELS = ["<50kb", "50-500kb", "0.5-5Mb", ">=5Mb"]


def manifest():
    m = pd.read_csv(HERE / "toga_assemblies.tsv", sep="\t")
    if len(m) != 681:
        raise SystemExit(f"expected 681 TOGA assemblies in the manifest, found {len(m)}")
    return m


def read_gene_calls(path):
    """GENE-level class of every reference gene in one loss_summ_data.tsv.gz -> dict gene -> class."""
    calls = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                a = line.rstrip("\n").split("\t")
                if a[1] in calls:
                    print(f"WARNING duplicate GENE row {a[1]} in {path}", file=sys.stderr)
                if a[2] not in CODE:
                    raise SystemExit(f"unknown TOGA class {a[2]!r} in {path}")
                calls[a[1]] = a[2]
    if not calls:
        raise SystemExit(f"no GENE rows in {path}")
    return calls


def class_matrix():
    """Genes x assemblies matrix of class codes (int8, -1 = no call) and the assembly table."""
    from concurrent.futures import ThreadPoolExecutor
    m = manifest()
    # the files are read in parallel threads only to hide file-system latency; results keep the manifest order
    with ThreadPoolExecutor(max_workers=6) as ex:
        all_calls = list(ex.map(lambda d: read_gene_calls(TOGA / d / "loss_summ_data.tsv.gz"), m["dir"]))
    cols, recs = [], []
    for row, calls in zip(m.itertuples(index=False), all_calls):
        recs.append(pd.Series({g: CODE[c] for g, c in calls.items()}, dtype="int8", name=row.assembly))
        cols.append(row.assembly)
    W = pd.concat(recs, axis=1).fillna(-1).astype("int8").sort_index()
    W.columns = cols
    return m, W


def save_matrix(W):
    (DL / "work").mkdir(parents=True, exist_ok=True)
    W.to_parquet(DL / "work" / "class_matrix.parquet")


def load_matrix():
    """The matrix written by 01_toga_pairs.py (rebuilt on every full run)."""
    return manifest(), pd.read_parquet(DL / "work" / "class_matrix.parquet")


# TOGA files two species under two genus names each; both names refer to the same species (the eastern gray squirrel
# and the white-bellied pangolin), so their assemblies are compared as one species.
SYNONYMS = {"Neosciurus_carolinensis": "Sciurus_carolinensis", "Manis_tricuspis": "Phataginus_tricuspis"}


def binomial(name):
    t = name.split("_")
    b = name if len(t) < 3 or t[1].startswith("sp") else "_".join(t[:2])
    return SYNONYMS.get(b, b)


def assembly_table(m, W):
    ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t")
    ov = ov.rename(columns={"Assembly name": "assembly", "contig N50 (bp)": "n50", "Taxonomic Lineage": "lineage",
                            "Species": "species", "NCBI accession / source": "accession"})
    A = m.copy()
    parts = A["dir"].str.split("/").str[1].str.split("__")
    A["clade"] = A["dir"].str.split("/").str[0]
    # TOGA lists some subspecies (and several assemblies of one species) under trinomial folder names; species are
    # the binomial (genus and species epithet), so that, for example, Canis_lupus_dingo and Canis_lupus_familiaris are
    # one species. Unnamed species ("Microcebus_sp._3_GT-2019") keep their full name, and the genus synonyms in
    # SYNONYMS are merged.
    A["taxon_dir"] = parts.str[0]
    A["species_dir"] = A["taxon_dir"].map(binomial)
    A = A.merge(ov[["assembly", "species", "n50", "lineage", "accession"]], on="assembly", how="left")
    for c in CLASSES:
        A[c] = [(W[a].values == CODE[c]).sum() for a in A.assembly]
    A["total"] = A[CLASSES].sum(axis=1)
    A["intact_frac"] = A.I / A.total
    A["no_n50"] = A.n50.isna()
    A["bin"] = pd.cut(A.n50.fillna(1e13), bins=BINS, labels=BIN_LABELS, right=False).astype(str)
    A.loc[A.no_n50, "bin"] = "no N50"

    def family(lin):
        if not isinstance(lin, str):
            return None
        fams = [t.strip() for t in lin.split(";") if t.strip().endswith("idae")]
        return fams[-1] if fams else None
    A["family"] = A.lineage.map(family)
    fill = A.dropna(subset=["family"]).groupby("species_dir").family.first()
    A["family"] = A.family.fillna(A.species_dir.map(fill))
    gfill = A.dropna(subset=["family"]).assign(genus=lambda x: x.species_dir.str.split("_").str[0]).groupby("genus").family.first()
    miss = A.family.isna()
    A.loc[miss, "family"] = A.loc[miss, "species_dir"].str.split("_").str[0].map(gfill)
    # family-relative loss-call inflation: L / median L of the other species' assemblies in the family
    infl = []
    for r in A.itertuples(index=False):
        o = A[(A.family == r.family) & (A.species_dir != r.species_dir)]
        infl.append(r.L / o.L.median() if len(o) >= 3 else np.nan)
    A["L_inflation"] = infl
    return A
