"""Ontology helpers shared by the dll3-opcs scripts.

- Cell Ontology (cl-basic.obo): a cell type counts as a neuron if CL:0000540 (neuron) is among its is_a ancestors.
  A term that is obsolete in the pinned release is first mapped to its replaced_by term (for example
  CL:4023070, "caudal ganglionic eminence derived GABAergic cortical interneuron", maps to CL:4023064).
  A term absent from the release raises an error.
- Uberon (uberon-basic.obo): a tissue term is assigned to brain, spinal cord, or central nervous system when the
  corresponding Uberon term is among its is_a or part_of ancestors (brain first, then spinal cord, then CNS).
  Tissues that belong to the eye or to the pituitary gland are not counted as CNS, following CELLxGENE's own
  tissue_general convention, in which those tissues form their own general categories. White matter of cerebellum
  (UBERON:0002317) is linked to the cerebellum only by "overlaps" in Uberon, so it is assigned to brain explicitly.
- Adult: a development stage label of 18 or more years ("NN-year-old human stage"), a decade stage from the third
  decade on, an age band starting at 18 or later, or a label meaning adult ("human adult stage", "human aged stage",
  "human middle aged stage", "80 year-old and over human stage", ...).
"""
import re
from functools import lru_cache

BRAIN, SPINAL, CNS = "UBERON:0000955", "UBERON:0002240", "UBERON:0001017"
EYE, PITUITARY = "UBERON:0000970", "UBERON:0000007"
BRAIN_EXTRA = {"UBERON:0002317"}  # white matter of cerebellum: Uberon relates it to the cerebellum only by "overlaps"
NEURON = "CL:0000540"


def parse_obo(path, rels=("is_a",)):
    """Return ({term: {"name": str, "parents": set}} for non-obsolete [Term] stanzas, {obsolete term: replacement})."""
    terms, cur = {}, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("["):
                cur = {"parents": set(), "obsolete": False} if line == "[Term]" else None
                continue
            if cur is None or not line:
                continue
            if line.startswith("id: "):
                cur["id"] = line[4:].strip()
                terms[cur["id"]] = cur
            elif line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif line.startswith("is_obsolete: true"):
                cur["obsolete"] = True
            elif line.startswith("replaced_by: "):
                cur["replaced_by"] = line[len("replaced_by: "):].strip()
            elif line.startswith("is_a: ") and "is_a" in rels:
                cur["parents"].add(line[6:].split("!")[0].split("{")[0].strip())
            elif line.startswith("relationship: "):
                parts = line[len("relationship: "):].split()
                if parts[0] in rels:
                    cur["parents"].add(parts[1])
    live = {k: v for k, v in terms.items() if not v["obsolete"]}
    repl = {k: v["replaced_by"] for k, v in terms.items() if v["obsolete"] and "replaced_by" in v}
    return live, repl


class Ontology:
    def __init__(self, path, rels):
        self.t, self.replaced_by = parse_obo(path, rels)

    def resolve(self, term):
        """Map an obsolete term to its replacement; return '' if the term is not in this release."""
        seen = set()
        while term not in self.t and term in self.replaced_by and term not in seen:
            seen.add(term)
            term = self.replaced_by[term]
        return term if term in self.t else ""

    @lru_cache(maxsize=None)
    def ancestors(self, term):
        """Ancestors of term including itself."""
        out = {term}
        for p in self.t.get(term, {}).get("parents", ()):
            out |= self.ancestors(p)
        return frozenset(out)

    def name(self, term):
        return self.t.get(term, {}).get("name", "")


def tissue_class(uberon, term):
    """brain / spinal cord / central nervous system / '' for a tissue_ontology_term_id."""
    base = uberon.resolve(re.sub(r"\s*\(.*\)$", "", str(term)))
    if not base:
        print(f"warning: tissue {term} not found in the pinned Uberon release; not counted as CNS", flush=True)
        return ""
    anc = uberon.ancestors(base)
    if EYE in anc or PITUITARY in anc:
        return ""
    if BRAIN in anc or base in BRAIN_EXTRA:
        return "brain"
    if SPINAL in anc:
        return "spinal cord"
    if CNS in anc:
        return "central nervous system"
    return ""


def is_neuron(cl, term):
    if term == "unknown":  # CELLxGENE's placeholder for cells without a cell type
        return False
    t = cl.resolve(term)
    if not t:
        raise KeyError(f"cell type {term} is neither a live nor a replaced term in the pinned Cell Ontology")
    return NEURON in cl.ancestors(t)


ADULT_LABELS = {
    "human adult stage", "human aged stage", "human middle aged stage", "human late adulthood stage",
    "human early adulthood stage", "young adult stage", "80 year-old and over human stage",
}
DECADES = {"third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth"}


def is_adult(label):
    s = str(label).strip()
    m = re.match(r"^(\d+)-year-old human stage$", s)
    if m:
        return int(m.group(1)) >= 18
    m = re.match(r"^(\d+)-(\d+) year-old human stage$", s)
    if m:
        return int(m.group(1)) >= 18
    m = re.match(r"^(\w+) decade human stage$", s)
    if m:
        return m.group(1) in DECADES
    return s in ADULT_LABELS
