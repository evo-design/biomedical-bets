"""Shared settings for the soluble-st2-endothelium analysis: paths, gene identifiers, and small helpers."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "soluble-st2-endothelium"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# Human Ensembl genes (GTEx v8 uses GENCODE v26)
HUMAN = {"IL1RL1": "ENSG00000115602", "IL18R1": "ENSG00000115604", "CDH5": "ENSG00000179776", "PECAM1": "ENSG00000261371"}
# One-to-one orthologs (Ensembl gene ids of the same genes in each species)
ORTHO = {
    "Mus_musculus": {"IL1RL1": "ENSMUSG00000026069", "IL18R1": "ENSMUSG00000026070", "CDH5": "ENSMUSG00000031871",
                     "PECAM1": "ENSMUSG00000020717"},
    "Rattus_norvegicus": {"IL1RL1": "ENSRNOG00000014835", "IL18R1": "ENSRNOG00000015027", "CDH5": "ENSRNOG00000013324",
                          "PECAM1": "ENSRNOG00000066008"},
    "Macaca_mulatta": {"IL1RL1": "ENSMMUG00000009238", "IL18R1": "ENSMMUG00000009244", "CDH5": "ENSMMUG00000023525",
                       "PECAM1": "ENSMMUG00000011809"},
    "Homo_sapiens": HUMAN,
}
MOUSE_SYMBOL = {"IL1RL1": "Il1rl1", "IL18R1": "Il18r1", "CDH5": "Cdh5", "PECAM1": "Pecam1"}

# IL1RL1 transcripts in GENCODE v26 (GTEx v8). ENST00000233954 is ST2L, the only full-length transcript with the
# transmembrane and intracellular (TIR) exons. The three other protein-coding transcripts end in the soluble ST2 exon.
ST2L_TX = "ENST00000233954"
SOLUBLE_CODING_TX = ["ENST00000311734", "ENST00000404917", "ENST00000409584"]
# Junctions (GRCh38 intron coordinates, as named by the GTEx portal)
JX_ST2L = "chr2_102343416_102347944"     # exon 8 donor to the transmembrane exon: ST2L only
JX_SHARED = "chr2_102343178_102343269"   # upstream junction carried by both soluble ST2 and ST2L
JX_ST2L_DOWN = ["chr2_102348092_102349078", "chr2_102349247_102351535"]  # two further ST2L-only junctions

GTEX_TISSUES = ["Lung", "Kidney_Cortex", "Adipose_Visceral_Omentum", "Adipose_Subcutaneous", "Heart_Left_Ventricle",
                "Artery_Aorta", "Skin_Not_Sun_Exposed_Suprapubic", "Spleen", "Whole_Blood"]


def gtex_api(name):
    return json.loads((IN / "gtex_api" / f"{name}.json").read_text())["data"]


def log(*a):
    print(*a, flush=True)
