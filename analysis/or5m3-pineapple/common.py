"""Shared helpers for analysis/or5m3-pineapple: paths, 1000 Genomes haplotypes, liftover, summary-statistic alignment,
and LD-based joint and conditional tests on z-scores."""
import gzip
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "or5m3-pineapple"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"
RES = HERE / "results"
VCF = DL / "g1k" / "ALL.chr11_55400000_57000000.phase3.vcf.gz"
PANEL = DL / "g1k" / "integrated_call_samples_v3.20130502.ALL.panel"
CHAIN = DL / "ucsc" / "hg38ToHg19.over.chain.gz"
ODORS = ["pineapple", "banana", "cinnamon", "cloves", "coffee", "fish", "leather", "lemon", "liquorice", "orange",
         "peppermint", "rose", "SCORE"]

# Variants (GRCh37 position, rsid, 1000 Genomes ref, alt). The alt allele is the minor allele in Europeans and the
# allele carried on the lead haplotype for every variant below.
VAR = {
    "lead": ("rs669453", 56260651, "A", "C"),            # Forster et al. 2025 pineapple lead (GRCh38 56,493,175)
    "84F": ("rs605734", 56237722, "T", "A"),             # OR5M3 p.Leu84Phe
    "3S": ("rs77400854", 56237966, "T", "C"),            # OR5M3 p.Asn3Ser (removes the N-glycosylation sequon)
    "M10_I313T": ("rs10896488", 56344260, "A", "G"),     # OR5M10 p.Ile313Thr
    "M10_fs116": ("rs148438199", 56344843, None, None),  # OR5M10 p.Ala116GlyfsTer37 (deletion)
    "M1_fs143": ("rs72003051", 56380546, None, None),    # OR5M1 p.Cys143TrpfsTer19 (deletion)
    "M11_Y126X": ("rs17547284", 56310356, None, None),   # OR5M11 p.Tyr126Ter
    "M9_K270R": ("rs1945237", 56230069, "T", "C"),       # OR5M9 p.Lys270Arg (one of four OR5M9 missense alleles on 3S)
    "L2": (None, 55675470, None, None),                  # Forster's second 11q12.1 pineapple locus (GRCh38 ~55.9 Mb)
}


def load_haps():
    """1000 Genomes phase 3 haplotypes for the window: biallelic sites with at least 3 alt copies. Cached as npz."""
    WORK.mkdir(parents=True, exist_ok=True)
    npz = WORK / "haps.npz"
    if npz.exists():
        d = np.load(npz, allow_pickle=False)
        return {k: d[k] for k in d.files}
    ids, pos, ref, alt, rows = [], [], [], [], []
    samples = None
    with gzip.open(VCF, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            p = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = p[9:]
                continue
            if "," in p[4]:
                continue  # multiallelic
            gt = "".join(p[9:]).replace("|", "")
            h = np.frombuffer(gt.encode(), dtype=np.uint8) - 48
            if len(h) != 2 * len(samples):
                raise ValueError(f"unphased or missing genotypes at {p[1]}")
            if h.sum() < 3:
                continue
            ids.append(p[2]); pos.append(int(p[1])); ref.append(p[3]); alt.append(p[4]); rows.append(h.astype(np.int8))
    pan = {l.split("\t")[0]: l.split("\t")[2] for l in PANEL.read_text().splitlines()[1:]}
    out = dict(H=np.vstack(rows), ids=np.array(ids), pos=np.array(pos), ref=np.array(ref), alt=np.array(alt),
               samples=np.array(samples), superpop=np.repeat(np.array([pan[s] for s in samples]), 2))
    np.savez_compressed(npz, **out)
    return out


def idx_of(d, key):
    rs, p, r, a = VAR[key]
    w = np.where(d["pos"] == p)[0]
    if rs is not None:
        w = [i for i in w if d["ids"][i] == rs]
    if len(w) != 1:
        raise ValueError(f"{key}: {len(w)} matches at {p}")
    i = int(w[0])
    if r is not None:
        assert (d["ref"][i], d["alt"][i]) == (r, a), (key, d["ref"][i], d["alt"][i])
    return i


def corr(x, y):
    x = x.astype(float); y = y.astype(float)
    if x.std() == 0 or y.std() == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


class Lift:
    """hg38 -> hg19 liftover for chr11 positions near the locus, from the UCSC chain (plus-strand blocks only)."""

    def __init__(self, lo=55_000_000, hi=57_500_000):
        blocks = []
        with gzip.open(CHAIN, "rt") as f:
            cur = None
            for line in f:
                p = line.split()
                if not p:
                    cur = None
                    continue
                if p[0] == "chain":
                    ok = p[2] == "chr11" and p[7] == "chr11" and p[4] == "+" and p[9] == "+"
                    cur = [int(p[5]), int(p[10])] if ok else None
                    continue
                if cur is None:
                    continue
                size = int(p[0])
                if cur[0] + size > lo and cur[0] < hi:
                    blocks.append((cur[0], cur[0] + size, cur[1]))
                if len(p) == 3:
                    cur[0] += size + int(p[1]); cur[1] += size + int(p[2])
        blocks.sort()
        self.st = np.array([b[0] for b in blocks]); self.en = np.array([b[1] for b in blocks])
        self.q = np.array([b[2] for b in blocks])

    def __call__(self, p38):
        z = p38 - 1
        i = np.searchsorted(self.st, z, side="right") - 1
        if i < 0 or z >= self.en[i]:
            return None
        return int(self.q[i] + (z - self.st[i]) + 1)


def forster_path(odor):
    return DL / "forster" / f"GWASMA_{odor}_all.chr11_55550000_57250000.tsv.gz"


def load_forster(odor, d, lift, eur):
    """Forster z per 1000 Genomes alt allele (NaN where unmatched), plus QC flags and raw rows by matrix index.
    Allele matching: exact allele pair; palindromic sites dropped if EUR frequency is 0.4-0.6 or differs by > 0.15;
    any site whose frequency differs from 1000 Genomes EUR by more than 0.2 is dropped."""
    af = d["H"][:, eur].mean(1)
    key = {}
    for k, p in enumerate(d["pos"]):
        key.setdefault(int(p), []).append(k)
    z = np.full(len(d["pos"]), np.nan)
    qc = np.zeros(len(d["pos"]), bool)
    raw = {}
    with gzip.open(forster_path(odor), "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            h = line.rstrip("\n").split("\t")
            p37 = lift(int(h[ix["base_pair_location"]]))
            if p37 is None or p37 not in key:
                continue
            ea, oa = h[ix["effect_allele"]], h[ix["other_allele"]]
            b, se, eaf = float(h[ix["beta"]]), float(h[ix["standard_error"]]), float(h[ix["effect_allele_frequency"]])
            for k in key[p37]:
                r_, a_ = str(d["ref"][k]), str(d["alt"][k])
                if (ea, oa) == (a_, r_):
                    s = 1
                elif (ea, oa) == (r_, a_):
                    s = -1
                else:
                    continue
                fa = eaf if s == 1 else 1 - eaf
                if {r_, a_} in ({"A", "T"}, {"C", "G"}) and (abs(fa - af[k]) > 0.15 or 0.4 < af[k] < 0.6):
                    continue
                if abs(fa - af[k]) > 0.2:
                    continue
                z[k] = s * b / se
                raw[k] = dict(pos38=int(h[ix["base_pair_location"]]), ea=ea, oa=oa, beta=b, se=se, eaf=eaf,
                              p=float(h[ix["p_value"]]), n=int(float(h[ix["n"]])), info=float(h[ix["info"]]),
                              n_stud=int(h[ix["n_stud"]]), sign=s)
                qc[k] = float(h[ix["info"]]) >= 0.9 and int(float(h[ix["n"]])) >= 0.9 * 18700 and int(h[ix["n_stud"]]) == 4
    return z, qc, raw


def std_rows(X, ix):
    Y = X[ix]
    return (Y - Y.mean(1, keepdims=True)) / Y.std(1, keepdims=True)


def ld(X, ix):
    Y = std_rows(X, ix)
    return Y @ Y.T / Y.shape[1]


def joint_chi2(X, z, S):
    """Joint chi-square (df = len(S)) of the variants in S from marginal z and reference LD."""
    R = ld(X, S)
    lam = np.linalg.solve(R, z[S])
    return float(z[S] @ lam), lam


def conditional_z(X, z, S, ok):
    """Approximate conditional z of each variant in ok given the set S (summary statistics + reference LD)."""
    Y = std_rows(X, ok); YS = std_rows(X, S)
    RjS = Y @ YS.T / Y.shape[1]; RSS = YS @ YS.T / YS.shape[1]
    A = np.linalg.solve(RSS, RjS.T).T
    var = 1 - np.einsum("ij,ij->i", A, RjS)
    zc = (z[ok] - A @ z[S]) / np.sqrt(np.clip(var, 1e-9, None))
    zc[var < 0.05] = np.nan
    return zc
