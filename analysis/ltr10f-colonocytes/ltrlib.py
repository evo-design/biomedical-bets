"""Shared helpers for the ltr10f-colonocytes analysis: populations, enrichment statistics and the two-level bootstrap."""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

BASE = DATA / "ltr10f-colonocytes"
AGG = BASE / "agg"
REG = BASE / "regions"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)
SEED = 20261224
B_MAIN = 10_000

# ---------------------------------------------------------------- populations
# Each population: dataset, sample classes, cell groups (None = all groups; a prefix ending in ':' = a compartment).
POPS = {
    # Becker et al. 2022 (one study, one protocol)
    "N_col": ("becker", ["normal_donor"], ["epi:Enterocytes"]),
    "NFAP_col": ("becker", ["fap_unaffected"], ["epi:Enterocytes"]),
    "N_best4": ("becker", ["normal_donor"], ["epi:Best4+ Enterocytes"]),
    "N_immcol": ("becker", ["normal_donor"], ["epi:Immature Enterocytes"]),
    "N_prog": ("becker", ["normal_donor"], ["epi:Enterocyte Progenitors"]),
    "N_TA": ("becker", ["normal_donor"], ["epi:TA1", "epi:TA2"]),
    "N_stem": ("becker", ["normal_donor"], ["epi:Stem"]),
    "N_goblet": ("becker", ["normal_donor"], ["epi:Goblet", "epi:Immature Goblet"]),
    "N_epi": ("becker", ["normal_donor"], ["epi:"]),
    "N_str": ("becker", ["normal_donor"], ["str:"]),
    "N_imm": ("becker", ["normal_donor"], ["imm:"]),
    "N_tissue": ("becker", ["normal_donor"], None),
    "NFAP_stem": ("becker", ["fap_unaffected"], ["epi:Stem"]),
    "NFAP_TA": ("becker", ["fap_unaffected"], ["epi:TA1", "epi:TA2"]),
    "P_epi": ("becker", ["polyp"], ["epi:"]),
    "P_strict": ("becker", ["polyp"], ["epi:Stem", "epi:TA1", "epi:TA2"]),
    "T": ("becker", ["carcinoma"], ["epi:"]),
    "T_strict": ("becker", ["carcinoma"], ["epi:Stem", "epi:TA1", "epi:TA2"]),
    "T_stem": ("becker", ["carcinoma"], ["epi:Stem"]),
    "T_TA": ("becker", ["carcinoma"], ["epi:TA1", "epi:TA2"]),
    "T_tissue": ("becker", ["carcinoma"], None),
    "T_str": ("becker", ["carcinoma"], ["str:"]),
    "T_imm": ("becker", ["carcinoma"], ["imm:"]),
    # GSE273194, control ascending colon (another laboratory)
    "G273_col": ("gse273194", ["normal_control"], ["epi:Colonocyte"]),
    "G273_early": ("gse273194", ["normal_control"], ["epi:Early_Colonocyte"]),
    "G273_stem": ("gse273194", ["normal_control"], ["epi:AC_Stem"]),
    "G273_goblet": ("gse273194", ["normal_control"], ["epi:AC_Goblet"]),
    "G273_tissue": ("gse273194", ["normal_control"], None),
    # GSE184462, GTEx transverse colon (another laboratory)
    "G184_ep1": ("gse184462", ["normal_gtex"], ["Colon Epithelial Cell 1"]),
    "G184_ep2": ("gse184462", ["normal_gtex"], ["Colon Epithelial Cell 2"]),
    "G184_ep3": ("gse184462", ["normal_gtex"], ["Colon Epithelial Cell 3"]),
    "G184_goblet": ("gse184462", ["normal_gtex"], ["Colonic Goblet Cell"]),
    "G184_tissue": ("gse184462", ["normal_gtex"], None),
    # TCGA scATAC colon adenocarcinoma malignant cells (another laboratory)
    "TCGA_mal": ("tcga", ["tcga_coad"], ["mal:malignant"]),
}


def in_pop(df, pop):
    ds, classes, groups = POPS[pop]
    m = (df.dataset == ds) & df.sample_class.isin(classes)
    if pop.startswith("G184"):
        m &= df["sample"].str.startswith("colon_transverse")
    if groups is not None:
        g = df.group.astype(str)
        gm = np.zeros(len(df), bool)
        for x in groups:
            gm |= g.str.startswith(x).to_numpy() if x.endswith(":") else (g == x).to_numpy()
        m &= gm
    return m.to_numpy()


def load_cells():
    c = pd.read_parquet(AGG / "cells.parquet")
    c["bg"] = c.n_ins - c.blacklist
    return c


def effective_genome():
    return int(pd.read_csv(REG / "effective_bp.tsv", sep="\t", index_col=0).effective_bp.sum())


def set_bp():
    z = np.load(REG / "sets.npz")
    out = {}
    for k in z.files:
        name, c, se = k.split("|")
        if se == "s":
            out[name] = out.get(name, 0) + int((z[f"{name}|{c}|e"] - z[k]).sum())
    return out


# ---------------------------------------------------------------- statistics
def log2_ratio(num, bp_num, den, bp_den):
    return np.log2((num / bp_num) / (den / bp_den))


def donor_values(cells, num, bp_num, den, bp_den, weights=None):
    """Per-donor log2 enrichment from summed cell counts (optionally weighted)."""
    w = np.ones(len(cells)) if weights is None else weights
    g = cells.assign(_n=cells[num] * w, _d=cells[den] * w).groupby("donor")[["_n", "_d"]].sum()
    return pd.Series(log2_ratio(g._n.to_numpy(), bp_num, g._d.to_numpy(), bp_den), index=g.index)


def cell_boot(cells, num, bp_num, den, bp_den, B, rng, weights=None):
    """B cell-level bootstrap replicates (Poisson weights) of each donor's log2 enrichment: dict donor -> array."""
    out = {}
    for d, g in cells.groupby("donor", sort=True):
        n_ = g[num].to_numpy(float)
        d_ = g[den].to_numpy(float)
        w0 = np.ones(len(g)) if weights is None else weights[cells.donor.to_numpy() == d]
        reps = np.empty(B)
        for s in range(0, B, 500):
            k = min(500, B - s)
            w = rng.poisson(1.0, size=(k, len(g))) * w0
            reps[s:s + k] = log2_ratio(w @ n_, bp_num, w @ d_, bp_den)
        out[d] = reps
    return out


def two_level(boot_a, boot_b, B, rng):
    """Replicates of mean(A donors) - mean(B donors): donors resampled within group, then each donor's cell replicate."""
    da, db = sorted(boot_a), sorted(boot_b)
    A = np.vstack([boot_a[d] for d in da])
    Bm = np.vstack([boot_b[d] for d in db])
    ia = rng.integers(0, len(da), size=(B, len(da)))
    ib = rng.integers(0, len(db), size=(B, len(db)))
    cols = np.arange(B)[:, None]
    return A[ia, cols].mean(1) - Bm[ib, cols].mean(1)


def contrast(cells_a, cells_b, num, bp_num, den, bp_den, B=B_MAIN, seed=SEED, wa=None, wb=None):
    """Estimate (mean donor log2 A - mean donor log2 B) with a two-level bootstrap 95% CI."""
    rng = np.random.default_rng(seed)
    va = donor_values(cells_a, num, bp_num, den, bp_den, wa)
    vb = donor_values(cells_b, num, bp_num, den, bp_den, wb)
    ba = cell_boot(cells_a, num, bp_num, den, bp_den, B, rng, wa)
    bb = cell_boot(cells_b, num, bp_num, den, bp_den, B, rng, wb)
    reps = two_level(ba, bb, B, rng)
    est = float(va.mean() - vb.mean())
    lo, hi = np.percentile(reps, [2.5, 97.5])
    return dict(est=est, lo=float(lo), hi=float(hi), n_a=len(va), n_b=len(vb), cells_a=len(cells_a),
                cells_b=len(cells_b), donors_a=va.round(4).to_dict(), donors_b=vb.round(4).to_dict())


def stable_rng(*parts):
    """A generator seeded by SEED and a hash of the given labels (independent of call order)."""
    return np.random.default_rng([SEED, zlib.crc32("|".join(map(str, parts)).encode())])


class BootCache:
    """Cell-level bootstrap replicates per (population, numerator, denominator, weight tag), computed once."""

    def __init__(self, cells, bp, B=B_MAIN):
        self.cells, self.bp, self.B, self.store = cells, bp, B, {}

    def get(self, pop, num, den, weights=None, tag=""):
        key = (pop, num, den, tag)
        if key not in self.store:
            c = self.cells[in_pop(self.cells, pop)]
            self.store[key] = (donor_values(c, num, self.bp[num], den, self.bp[den], weights),
                               cell_boot(c, num, self.bp[num], den, self.bp[den], self.B, stable_rng(*key), weights),
                               len(c))
        return self.store[key]

    def contrast(self, a, b, num, den, wa=None, wb=None, tag_a="", tag_b="", name=""):
        va, ba, na = self.get(a, num, den, wa, tag_a)
        vb, bb, nb = self.get(b, num, den, wb, tag_b)
        reps = two_level(ba, bb, self.B, stable_rng("two_level", name or f"{a}|{b}|{num}|{den}|{tag_a}|{tag_b}"))
        lo, hi = np.percentile(reps, [2.5, 97.5])
        return dict(est=float(va.mean() - vb.mean()), lo=float(lo), hi=float(hi), n_a=len(va), n_b=len(vb),
                    cells_a=na, cells_b=nb, donors_a=va.round(4).to_dict(), donors_b=vb.round(4).to_dict())


def lg_with_totals(cells, lg):
    """Library-group table with summed per-cell totals (promoter and background insertions) joined in row order."""
    t = cells.groupby(["dataset", "library", "group"], observed=True)[["prom", "bg", "n_ins", "n_frag"]].sum()
    out = lg.join(t, on=["dataset", "library", "group"])
    out[["prom", "bg", "n_ins", "n_frag"]] = out[["prom", "bg", "n_ins", "n_frag"]].fillna(0)
    return out


def by_donor(lgt, mat, pop):
    """Sum matrix rows (aligned with lgt) over the library-groups of a population, by donor."""
    m = in_pop(lgt, pop)
    sub = lgt[m]
    donors = sorted(sub.donor.unique())
    M = np.vstack([mat[np.flatnonzero(m)[sub.donor.to_numpy() == d]].sum(0) for d in donors])
    prom = np.array([sub.prom[sub.donor == d].sum() for d in donors], float)
    bg = np.array([sub.bg[sub.donor == d].sum() for d in donors], float)
    return donors, M, prom, bg


def nearest_gene(df, genes, maxd=100_000):
    """Nearest gene TSS to each interval midpoint, if within maxd; returns (gene names, distances)."""
    mid = ((df.start + df.end) // 2).to_numpy()
    out_g, out_d = np.array([""] * len(df), dtype=object), np.full(len(df), np.nan)
    for c in df.chrom.unique():
        i = np.flatnonzero(df.chrom.to_numpy() == c)
        gg = genes[genes.chrom == c].sort_values("tss")
        if gg.empty:
            continue
        t = gg.tss.to_numpy()
        j = np.clip(np.searchsorted(t, mid[i]), 1, len(t) - 1)
        left_closer = np.abs(mid[i] - t[j - 1]) <= np.abs(t[j] - mid[i])
        k = np.where(left_closer, j - 1, j)
        if len(t) == 1:
            k = np.zeros(len(i), int)
        d = np.abs(mid[i] - t[k])
        out_g[i] = np.where(d <= maxd, gg.gene.to_numpy()[k], "")
        out_d[i] = np.where(d <= maxd, d, np.nan)
    return out_g, out_d
