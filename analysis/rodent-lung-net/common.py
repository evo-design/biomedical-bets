"""Shared settings for the rodent-lung-net analysis: paths, datasets, and the endothelial class of each author label."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "rodent-lung-net"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# label: (CELLxGENE dataset id, species, author-label column, display name)
DATASETS = {
    "tms10x": ("48b37086-25f7-4ecd-be66-f5bb378e3aea", "mouse", "free_annotation", "Tabula Muris Senis, 10x"),
    "tmsfacs": ("98e5ea9f-16d6-47ec-a529-686e76515e39", "mouse", "free_annotation", "Tabula Muris Senis, Smart-seq2"),
    "mmlungdev": ("047d57f2-4d14-45de-aa98-336c6f583750", "mouse", "reported_cell_type", "Mouse lung development atlas"),
    "ts": ("53d208b0-2cfd-4366-9866-c3c6114081bc", "human", "free_annotation", "Tabula Sapiens"),
    "trav10x": ("8c42cfd0-0b0a-46d5-910c-fc833d83c45e", "human", "free_annotation", "Human lung cell atlas, 10x"),
    "travss2": ("e04daea4-4412-45b5-989e-76a9be070a89", "human", "free_annotation", "Human lung cell atlas, Smart-seq2"),
    "hlca": ("9f222629-9e39-47d0-b83f-e08d610c7479", "human", "ann_finest_level", "Human Lung Cell Atlas"),
}
HUMAN_GENES = ["SLC6A2", "SLC6A4", "SLC22A3", "VWF", "ACKR1", "NR2F2", "CPE", "CA4", "GPIHBP1", "GJA5", "PROX1",
               "PECAM1", "CLDN5", "PTPRC"]
MOUSE_GENES = ["Slc6a2", "Slc6a4", "Slc22a3", "Vwf", "Ackr1", "Nr2f2", "Cpe", "Car4", "Gpihbp1", "Gja5", "Prox1",
               "Pecam1", "Cldn5", "Ptprc"]
REQUIRED = {"SLC6A2", "SLC6A4"}  # the step stops if either is missing; missing markers are reported and left empty

# Lung tissue in each dataset, and the developmental stage kept (None = all). The Human Lung Cell Atlas also holds
# nasal samples (tissue "nose", including chronic rhinitis); they are excluded here.
LUNG = {"tms10x": (["lung"], None), "tmsfacs": (["lung"], None), "mmlungdev": (["lung"], "early adult stage"),
        "ts": (["lung"], None), "trav10x": (["lung"], None), "travss2": (["lung"], None),
        "hlca": (["lung", "lung parenchyma", "respiratory airway"], None)}

# Author label -> endothelial class. Labels not listed are not endothelial (or not used).
EC_CLASS = {
    "tms10x": {"Artery": "artery", "Capillary": "capillary", "Capillary Aerocyte": "aerocyte", "Vein": "vein",
               "Lympatic": "lymphatic"},
    "tmsfacs": {"Artery": "artery", "Capillary": "capillary", "Capillary Aerocyte": "aerocyte", "Vein": "vein",
                "Lympatic": "lymphatic"},
    "mmlungdev": {"macro EC Arterial": "artery", "Cap EC": "capillary", "Car4 EC": "aerocyte",
                  "macro EC Venous": "vein", "Lymphatic EC": "lymphatic"},
    "ts": {"endothelial cell of artery": "artery", "capillary endothelial cell": "capillary",
           "capillary aerocyte": "aerocyte", "vein endothelial cell": "vein",
           "endothelial cell of lymphatic vessel": "lymphatic", "Bronchial vessel endothelial cell": "bronchial",
           "lung microvascular endothelial cell": "other EC"},
    "trav10x": {"Artery": "artery", "Capillary": "capillary", "Capillary Intermediate 1": "capillary",
                "Capillary Intermediate 2": "capillary", "Capillary Aerocyte": "aerocyte", "Vein": "vein",
                "Lymphatic": "lymphatic", "Bronchial Vessel 1": "bronchial", "Bronchial Vessel 2": "bronchial"},
    "travss2": {"Artery": "artery", "Capillary": "capillary", "Capillary Intermediate 1": "capillary",
                "Capillary Intermediate 2": "capillary", "Capillary Aerocyte": "aerocyte", "Vein": "vein",
                "Lymphatic": "lymphatic", "Bronchial Vessel 1": "bronchial", "Bronchial Vessel 2": "bronchial"},
    "hlca": {"EC arterial": "artery", "EC general capillary": "capillary", "EC aerocyte capillary": "aerocyte",
             "EC venous pulmonary": "vein", "Lymphatic EC mature": "lymphatic",
             "Lymphatic EC differentiating": "lymphatic", "Lymphatic EC proliferating": "lymphatic",
             "EC venous systemic": "bronchial"},
}
CLASSES = ["artery", "capillary", "aerocyte", "vein", "lymphatic", "bronchial"]


def log(*a):
    print(*a, flush=True)
