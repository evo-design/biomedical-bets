"""Definitions shared by the safe-antigen-calibration scripts.

Genes. Positives are targets of engineered T cells or antibodies whose on-target, off-tumor toxicity in patients has
a named normal cell type; each comes with its clinical site cell types. Safe negatives are cancer-testis
antigens targeted by engineered T cells without reported on-target, off-tumor toxicity. WT1 is a stress negative
(reported, never used for the threshold); DLL3 is a reference point for one of our other pages and plays no part in
any test.
"""
import re

import numpy as np

GENES = {"CEACAM5": "ENSG00000105388", "CA9": "ENSG00000107159", "ERBB2": "ENSG00000141736",
         "MAGEA12": "ENSG00000213401", "TNFRSF17": "ENSG00000048462", "PSCA": "ENSG00000167653",
         "MLANA": "ENSG00000120215", "PMEL": "ENSG00000185664", "CLDN18": "ENSG00000066405",
         "GPRC5D": "ENSG00000111291", "MAGEA4": "ENSG00000147381", "CTAG1B": "ENSG00000184033",
         "CTAG2": "ENSG00000126890", "WT1": "ENSG00000184937", "DLL3": "ENSG00000090932"}
POS = ["CEACAM5", "CA9", "ERBB2", "MAGEA12", "PSCA", "MLANA", "PMEL", "CLDN18", "TNFRSF17", "GPRC5D"]
NEG = ["MAGEA4", "CTAG1B", "CTAG2"]
DOUBTFUL = ["TNFRSF17", "MAGEA12"]  # brain sites whose link to on-target toxicity is uncertain (see README)
LABEL = {"CEACAM5": "CEACAM5", "CA9": "CA9", "ERBB2": "ERBB2", "MAGEA12": "MAGEA12", "TNFRSF17": "BCMA",
         "PSCA": "PSCA", "MLANA": "MLANA", "PMEL": "PMEL", "CLDN18": "CLDN18", "GPRC5D": "GPRC5D"}
SITE_LABEL = {"CEACAM5": "colon epithelium", "CA9": "bile duct", "ERBB2": "lung epithelium",
              "MAGEA12": "brain neurons", "TNFRSF17": "brain neurons", "PSCA": "bladder urothelium",
              "MLANA": "melanocytes", "PMEL": "melanocytes", "CLDN18": "stomach epithelium",
              "GPRC5D": "tongue and skin keratinocytes"}
MIN_CELLS = 200
Z = 1.959964
THYMIC = {"CL:0002364", "CL:0002365", "CL:0002293"}

# Cell Ontology classes used for site masks and eligibility (is_a ancestry in the pinned release)
CLASSES = {"epithelial": "CL:0000066", "cholangiocyte": "CL:1000488", "neuron": "CL:0000540",
           "melanocyte": "CL:0000148", "keratinocyte": "CL:0000312", "germ": "CL:0000586",
           "trophoblast": "CL:0000351", "hematopoietic": "CL:0000988"}


def wilson_lb(k, n, z=Z):
    k = np.asarray(k, float)
    n = np.asarray(n, float)
    p = k / n
    den = 1 + z * z / n
    cen = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return np.where(k == 0, 0.0, np.clip(cen - half, 0, 1))  # exactly 0 when no cell is positive


def wilson_ub(k, n, z=Z):
    k = np.asarray(k, float)
    n = np.asarray(n, float)
    p = k / n
    den = 1 + z * z / n
    cen = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return np.where(k == n, 1.0, np.clip(cen + half, 0, 1))


def site_mask(gene, X):
    """Clinical site contexts (Cell Ontology cell type x CELLxGENE tissue_general)."""
    tg, ct = X.tissue_general, X.cell_type.fillna("")
    epi = X.is_epithelial
    if gene == "CEACAM5":
        return tg.isin(["colon", "large intestine"]) & epi
    if gene == "CA9":
        return ((tg == "liver") & X.is_cholangiocyte) | ((tg == "gallbladder") & epi)
    if gene == "ERBB2":
        return tg.isin(["lung", "respiratory system"]) & epi
    if gene in ("MAGEA12", "TNFRSF17"):
        return (tg == "brain") & X.is_neuron
    if gene == "PSCA":
        return (tg == "bladder organ") & epi
    if gene in ("MLANA", "PMEL"):
        return X.is_melanocyte
    if gene == "CLDN18":
        return tg.isin(["stomach", "esophagogastric junction"]) & epi
    if gene == "GPRC5D":
        return (tg.isin(["skin of body", "tongue", "mucosa"])
                & (X.is_keratinocyte | ct.str.contains("hair follic|basal cell|keratinocyte", case=False)))
    raise KeyError(gene)


# ---------------------------------------------------------------- life stage and adulthood (development stage labels)
def life_stage(s):
    s = str(s).lower()
    if "unknown" in s or s in ("", "nan", "na"):
        return "unknown"
    if any(k in s for k in ("carnegie", "post-fertilization", "embryonic", "fetal", "embryo")):
        return "prenatal"
    return "postnatal"


ADULT_WORDS = ("human adult stage", "young adult stage", "human middle aged stage", "human late adulthood stage",
               "human aged stage", "mature stage", "adult stage", "80 year-old and over human stage",
               "human early adulthood stage")
NONADULT_WORDS = ("newborn", "infant", "child", "adolescent", "juvenile", "lmp month", "embryo", "fetal", "carnegie",
                  "post-fertilization", "month-old", "week-old", "day-old", "pediatric", "toddler", "neonat",
                  "under-1-year-old", "organogenesis")
DECADE = {"first": 0, "second": 10, "third": 20, "fourth": 30, "fifth": 40, "sixth": 50, "seventh": 60, "eighth": 70,
          "ninth": 80, "tenth": 90}


def stage_class(t):
    """adult / nonadult / unknown for one development stage label."""
    t = str(t).strip().lower()
    if t in ("", "unknown", "na", "nan"):
        return "unknown"
    if any(w in t for w in NONADULT_WORDS):
        return "nonadult"
    m = re.match(r"^(\d+)-year-old human stage$", t)
    if m:
        return "adult" if int(m.group(1)) >= 18 else "nonadult"
    m = re.match(r"^(\d+)-(\d+) year-old", t)
    if m:
        return "adult" if int(m.group(1)) >= 18 else "nonadult"
    m = re.match(r"^(\w+) decade human stage$", t)
    if m and m.group(1) in DECADE:
        return "adult" if DECADE[m.group(1)] >= 20 else "nonadult"
    if any(w in t for w in ADULT_WORDS):
        return "adult"
    return "unknown"


# ---------------------------------------------------------------- ontologies
def parse_obo(path, rels=("is_a",)):
    """{term: {"name", "parents", "obsolete", "replaced_by"}} for every [Term] stanza, obsolete ones included."""
    terms, cur = {}, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("["):
                cur = {"name": "", "parents": set(), "obsolete": False, "replaced_by": ""} if line == "[Term]" else None
                continue
            if cur is None or not line:
                continue
            if line.startswith("id: "):
                terms[line[4:].strip()] = cur
            elif line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif line == "is_obsolete: true":
                cur["obsolete"] = True
            elif line.startswith("replaced_by: "):
                cur["replaced_by"] = line[len("replaced_by: "):].strip()
            elif line.startswith("is_a: ") and "is_a" in rels:
                cur["parents"].add(line[6:].split("!")[0].split("{")[0].strip())
            elif line.startswith("relationship: "):
                parts = line[len("relationship: "):].split()
                if parts[0] in rels:
                    cur["parents"].add(parts[1])
    return terms


class Ontology:
    def __init__(self, path, rels=("is_a",)):
        self.t = parse_obo(path, rels)
        self._anc = {}

    def ancestors(self, term):
        """Ancestors of term, itself included (obsolete terms have no parents)."""
        if term in self._anc:
            return self._anc[term]
        self._anc[term] = frozenset([term])  # guards against cycles
        out = {term}
        for p in self.t.get(term, {}).get("parents", ()):
            out |= self.ancestors(p)
        self._anc[term] = frozenset(out)
        return self._anc[term]

    def resolve(self, term):
        seen = set()
        while term in self.t and self.t[term]["obsolete"] and self.t[term]["replaced_by"] and term not in seen:
            seen.add(term)
            term = self.t[term]["replaced_by"]
        return term

    def name(self, term):
        return self.t.get(term, {}).get("name", "")
