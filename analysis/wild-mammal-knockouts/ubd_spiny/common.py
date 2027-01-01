"""Shared paths and helpers for analysis/wild-mammal-knockouts/ubd_spiny."""
import json
import os
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "wild-mammal-knockouts/ubd_spiny"
D = DATA / SLUG
DL = D / "dl"
SEARCH = D / "search"        # per-genome miniprot and BLAST outputs of 01_search.sbatch (kept out of the repository)
RES = HERE / "results"
FIG = HERE / "figures"
GROUP_ORDER = ["spiny mouse", "gerbil", "murine"]

# mouse Ubd region used as the nucleotide query (GRCm39 chr17, Ensembl REST sequence)
REGION_START = 37_503_500
REGION_END = 37_508_000
REGION_FA = DL / "ensembl" / "mm39_chr17_37503500_37508000.fa"


def tool(name):
    """Path of a command-line tool: BLAST+ programs from BLAST_BIN if set, otherwise PATH."""
    b = os.environ.get("BLAST_BIN")
    if b and name in ("blastn", "blastp", "tblastn", "makeblastdb"):
        return str(Path(b) / name)
    p = shutil.which(name)
    if p is None:
        raise FileNotFoundError(f"{name} not found on PATH")
    return p


def ubd_structure():
    """Mouse Ubd canonical transcript (Ensembl): exons and coding start/end (end includes the stop codon)."""
    d = json.load(open(DL / "ensembl" / "Ubd_lookup.json"))
    t = next(t for t in d["Transcript"] if t.get("is_canonical"))
    exons = sorted((e["start"], e["end"]) for e in t["Exon"])
    return dict(transcript=t["id"], exons=exons, cds_start=t["Translation"]["start"], cds_end=t["Translation"]["end"],
                aa=t["Translation"]["length"])


def ubd_structure_saved():
    """The same structure as written to results/ by 02_locus.py, for the steps that run from results/ alone."""
    d = json.load(open(RES / "ubd_structure.json"))
    d["exons"] = [tuple(e) for e in d["exons"]]
    return d


def read_fasta(fn):
    seqs, name = {}, None
    for line in open(fn):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def assemblies():
    rows = []
    with open(HERE / "assemblies.tsv") as f:
        lines = [x for x in f if not x.startswith("#") and x.strip()]
    for line in lines:
        label, species, group, acc, name, note = (line.rstrip("\n").split("\t") + [""] * 6)[:6]
        rows.append(dict(label=label, species=species, group=group, accession=acc, ncbi_name=name, note=note))
    return rows
