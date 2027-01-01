"""Shared paths and helpers for analysis/rp1-arg793gly."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402

SLUG = "rp1-arg793gly"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"
RES = HERE / "results"
FIGS = HERE / "figures"
SITE_FIGS = REPO / "site" / "assets" / "figures" / SLUG

HUMAN_REF = "NP_006260.1"   # RP1 isoform 1, the MANE Select protein (NM_006269.2), 2,156 residues
SITE = 793                  # human residue number (1-based); reference Arg
CHR, POS38, POS37 = "chr8", 54626259, 55538819   # c.2377A>G, first base of codon 793 (GRCh38, GRCh37)
AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(text):
    """Parse FASTA text into a list of (header, sequence)."""
    out, head, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if head is not None:
                out.append((head, "".join(seq)))
            head, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if head is not None:
        out.append((head, "".join(seq)))
    return out


def window_call(target_by_human, human, target, pos=SITE):
    """Residue aligned to human position `pos` (1-based) and the validity rule used throughout:
    a standard amino acid, no gap within 3 residues on either side, and at least half of the aligned non-gap
    residues identical to human over 7 residues on either side (site excluded), with at least 8 non-gap positions.
    `target_by_human` maps 0-based human index -> 0-based target index (absent = gap)."""
    i = pos - 1
    res = target[target_by_human[i]] if i in target_by_human else "-"
    ctx = "".join(target[target_by_human[k]] if k in target_by_human else "-" for k in range(i - 7, i + 8))
    near_gap = any(k not in target_by_human for k in range(i - 3, i + 4))
    nongap = ident = 0
    for k in range(i - 7, i + 8):
        if k == i or k not in target_by_human:
            continue
        nongap += 1
        ident += target[target_by_human[k]] == human[k]
    valid = res in AA and not near_gap and nongap >= 8 and ident / max(nongap, 1) >= 0.5
    return res, ctx, ident, nongap, valid


def residue_groups(full_tree, residues):
    """Mammal groups used in Figure 1B: (name, member genome names), with the bowhead among baleen whales and
    'Other mammals' holding every genome in `residues` outside the named groups. `full_tree` is the 447-way tree."""
    def members(a, b):
        return {t.name for t in full_tree.common_ancestor(a, b).get_terminals()}

    groups = [("Primates", members("Homo_sapiens", "Microcebus_murinus")),
              ("Rodents", members("Mus_musculus", "Cavia_porcellus")),
              ("Rabbits and pikas", members("Oryctolagus_cuniculus", "Ochotona_princeps")),
              ("Bats", members("Myotis_lucifugus", "Pteropus_vampyrus")),
              ("Carnivores", members("Canis_lupus_familiaris", "Felis_catus")),
              ("Toothed whales", members("Tursiops_truncatus", "Kogia_breviceps")),
              ("Baleen whales", members("Balaenoptera_acutorostrata", "Eubalaena_japonica") | {"Balaena_mysticetus"}),
              ("Other artiodactyls", members("Bos_taurus", "Sus_scrofa")
               - members("Tursiops_truncatus", "Balaenoptera_acutorostrata"))]
    assigned = set().union(*[m for _, m in groups])
    groups.append(("Other mammals", set(residues) - assigned))
    return groups
