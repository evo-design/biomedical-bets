"""Shared paths and helpers for analysis/bowhead-leverage: species panel, tree, trait, and residue validity."""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402

SLUG = "bowhead-leverage"
DL = DATA / SLUG / "dl"
BUILT = DATA / SLUG / "build"      # written by 00_build_inputs.py
WORK = DATA / SLUG / "work"
RES = HERE / "results"
FIGS = HERE / "figures"
SITE_FIGS = REPO / "site" / "assets" / "figures" / SLUG
PROJ = BUILT / "proj"
HUMFAA = BUILT / "human_mane.faa"
TREE447 = DL / "ucsc" / "hg38.447way.scientificNames.nh.txt"
ANAGE = PUBLIC / "raw" / "anage_species_dataset.zip"

AASET = np.frombuffer(b"ACDEFGHIKLMNPQRSTVWY", dtype=np.uint8)
GAP = ord("-")
BOW, EGL, HUM = "Balaena_mysticetus", "Eubalaena_glacialis", "Homo_sapiens"
P_HIT = 1e-4          # significance threshold for a site-state
HIGH_LR, LOW_LR = 0.25, -0.09   # long-lived and short-lived carrier thresholds of the hit definitions
MIN_VALID = 30        # valid species for a site to be tested
PERM_SEED, N_PERM = 20261226, 200


def read_fasta(fn):
    seqs, cur = {}, None
    with open(fn) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = line[1:].strip()
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in seqs.items()}


def panel():
    """Panel species (55 public eutherian proteomes plus human; the 54 with AnAge values enter the scan) with origin group
    and 447-way tree tip."""
    sp = pd.read_csv(BUILT / "scan_species.tsv", sep="\t").fillna("")
    sp = sp[sp.role == "scan"][["species", "clade", "tree_tip"]]
    sp = pd.concat([sp, pd.DataFrame([dict(species=HUM, clade="Primates", tree_tip=HUM)])], ignore_index=True)
    fix = {"Physeter_catodon": "Kogia_breviceps", "Cervus_elaphus": "Elaphurus_davidianus"}   # own tip and listed proxy absent
    sp["tree_tip"] = [fix.get(s, t) for s, t in zip(sp.species, sp.tree_tip)]
    return sp.reset_index(drop=True)


def build_tree(variant="base"):
    """447-way tree pruned to the panel; species absent from the tree are grafted onto a close relative's tip, and
    species sharing a tip form a polytomy that splits the tip's terminal branch in half.
    variant 'proxyfull': the bowhead and the right whale each get the full proxy terminal branch (split at its base).
    variant 'equal': every branch length set to 1."""
    sp = panel()
    tree = Phylo.read(TREE447, "newick")
    tips = {t.name for t in tree.get_terminals()}
    missing = [t for t in sp.tree_tip if t not in tips]
    assert not missing, missing
    keep = set(sp.tree_tip)
    for t in list(tree.get_terminals()):
        if t.name not in keep:
            tree.prune(t)
    for tip, grp in sp.groupby("tree_tip"):
        clade = next(c for c in tree.get_terminals() if c.name == tip)
        names = list(grp.species)
        if len(names) == 1:
            clade.name = names[0]
        else:
            L = clade.branch_length or 0.0
            clade.name, clade.branch_length = None, L / 2
            clade.clades = [Clade(branch_length=L / 2, name=s) for s in names]
    assert sorted(t.name for t in tree.get_terminals()) == sorted(sp.species)
    if variant == "proxyfull":
        m = tree.common_ancestor(BOW, EGL)
        full = m.branch_length + [c for c in m.clades if c.name == BOW][0].branch_length
        m.branch_length = 0.0
        for c in m.clades:
            c.branch_length = full
    elif variant == "equal":
        for cl in tree.find_clades():
            if cl is not tree.root:
                cl.branch_length = 1.0
    elif variant != "base":
        raise ValueError(variant)
    return tree


def bm_cov(tree, species):
    """Brownian-motion covariance: shared root-to-MRCA path length for every pair."""
    depth = {}
    stack = [(tree.root, 0.0)]
    while stack:
        cl, d = stack.pop()
        depth[id(cl)] = d
        for c in cl.clades:
            stack.append((c, d + (c.branch_length or 0.0)))
    tips = {t.name: t for t in tree.get_terminals()}
    anc = {s: [tree.root] + tree.get_path(tips[s]) for s in species}
    n = len(species)
    V = np.zeros((n, n))
    for i in range(n):
        pa = anc[species[i]]
        for j in range(i, n):
            pb = anc[species[j]]
            k = 0
            while k < min(len(pa), len(pb)) and pa[k] is pb[k]:
                k += 1
            V[i, j] = V[j, i] = depth[id(pa[k - 1])]
    return V


def traits():
    """Longevity residual LR = residual of log10(maximum longevity) on log10(adult weight), OLS over all AnAge
    mammals with both values; rows sorted by LR (descending), species without AnAge values dropped."""
    sp = panel()
    with zipfile.ZipFile(ANAGE) as z:
        an = pd.read_csv(z.open("anage_data.txt"), sep="\t", dtype=str)
    an = an[an.Class == "Mammalia"].copy()
    an["sp"] = an.Genus + "_" + an.Species
    an["ml"] = pd.to_numeric(an["Maximum longevity (yrs)"], errors="coerce")
    an["wt"] = pd.to_numeric(an["Adult weight (g)"], errors="coerce").fillna(pd.to_numeric(an["Body mass (g)"], errors="coerce"))
    fit = an.dropna(subset=["ml", "wt"])
    fit = fit[(fit.ml > 0) & (fit.wt > 0)]
    slope, icpt = np.polyfit(np.log10(fit.wt), np.log10(fit.ml), 1)
    syn = {"Fukomys_damarensis": "Cryptomys_damarensis", "Nannospalax_galili": "Spalax_ehrenbergi",
           "Physeter_catodon": "Physeter_macrocephalus", "Pongo_abelii": "Pongo_pygmaeus", "Acomys_russatus": "Acomys_cahirinus"}
    an = an.set_index("sp")
    rows = []
    for s, c in zip(sp.species, sp.clade):
        a = syn.get(s, s)
        ml = an.loc[a, "ml"] if a in an.index else np.nan
        wt = an.loc[a, "wt"] if a in an.index else np.nan
        lr = np.log10(ml) - (slope * np.log10(wt) + icpt) if (ml == ml and wt == wt) else np.nan
        rows.append(dict(species=s, clade=c, anage_name=a, maxlon=ml, adult_wt_g=wt, LR=lr))
    tr = pd.DataFrame(rows).sort_values("LR", ascending=False)
    meta = dict(anage_n_mammals=int(len(fit)), slope=float(slope), intercept=float(icpt))
    return tr, meta


def origin_groups(tr):
    """Origin groups for the convergence rule: the panel's clade labels, with the manatee, the tenrec, and the
    elephants as their own groups."""
    grp = tr.clade.astype(str).copy()
    grp[tr.species == "Trichechus_manatus"] = "Sirenia"
    grp[tr.species == "Echinops_telfairi"] = "Tenrecidae"
    grp[tr.species.isin(["Elephas_maximus", "Loxodonta_africana"])] = "Proboscidea"
    return np.array(grp)


def window_sum(M, w):
    """Sum over the window [i-w, i+w] along axis 1, zero padded."""
    n, L = M.shape
    c = np.zeros((n, L + 2 * w + 1), np.int64)
    c[:, 1:] = np.cumsum(np.pad(M.astype(np.int64), ((0, 0), (w, w))), axis=1)
    return c[:, 2 * w + 1:] - c[:, :L]


def gene_matrix(sub, H, pos_of, ih):
    """Residue matrix (species x human positions) for one gene, and the validity mask: a standard amino acid, no gap
    within 3 residues, and at least half of the aligned non-gap residues identical to human over 7 residues on either
    side (site excluded), with at least 8 present. Human is always valid."""
    nS, L = len(pos_of), len(H)
    Hb = np.frombuffer(H.encode(), np.uint8)
    M = np.full((nS, L), GAP, np.uint8)
    for code, seq in zip(sub.code.values, sub.seq.values):
        if code in pos_of and len(seq) == L:
            M[pos_of[code]] = np.frombuffer(seq.encode(), np.uint8)
    if ih is not None:
        M[ih] = Hb
    isaa = np.isin(M, AASET)
    nongap = M != GAP
    same = isaa & (M == Hb[None, :])
    gap7 = window_sum(~nongap, 3)
    ng15 = window_sum(nongap, 7) - nongap
    eq15 = window_sum(same, 7) - same
    ident = np.divide(eq15, ng15, out=np.zeros(eq15.shape), where=ng15 > 0)
    valid = isaa & (gap7 == 0) & (ng15 >= 8) & (ident >= 0.5)
    if ih is not None:
        valid[ih] = True
    return M, Hb, isaa, valid
