"""Shared helpers for the poison-exon-dosage analysis: paths, recount3 junction I/O, junction shares, binomial GLMs."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.stats as st

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402

SLUG = "poison-exon-dosage"
BIG = DATA / SLUG                                 # downloads and intermediates for this bet
R3 = BIG / "recount3"
SNAP = BIG / "snaptron"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIGS = HERE / "figures"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
DEPMAP = PUBLIC / "data" / "depmap_24q4"
CLINGEN_HI = PUBLIC / "data" / "clingen" / "ClinGen_haploinsufficiency_gene_GRCh38.bed"

# SON poison exon (GENCODE v44, + strand). The 80-nt exon (33,572,551-33,572,630) and an 880-nt long form that starts at
# 33,571,751 share their 5' splice site, so both use the exit junction below. "skip" is the productive junction from the
# upstream exon to the downstream exon; the entry junctions lead into the short and long forms.
SON = {"chrom": "chr21", "strand": "+",
       "skip": (33569088, 33573307), "exit": (33572631, 33573307),
       "entry_short": (33569088, 33572550), "entry_long": (33569088, 33571750)}

# Splicing regulators with published NMD-coupled autoregulation, a list drawn from the literature alone: SR proteins and
# hnRNPs (Lareau et al. 2007; Ni et al. 2007; Leclair et al. 2020, cited on the page) and genes from later single-gene
# studies that the page does not cite one by one (for example TARDBP, FUS, SNRPB, HNRNPA2B1, RBM39, CIRBP, and RBM3).
SR_POS = ["SRSF2", "SRSF3", "SRSF5", "SRSF6", "SRSF7", "TRA2A", "TRA2B", "HNRNPL", "HNRNPDL", "PTBP1", "SNRNP70", "SRSF11",
          "SRSF1", "SRSF10", "SRSF4", "SRSF9", "RBM39", "HNRNPA2B1", "TARDBP", "FUS", "SNRPB", "CIRBP", "RBM3"]


def proj_dir(p):
    return R3 / p


def read_rr(p):
    """Junction coordinates of a recount3 project; row i (0-based) is MatrixMarket row i+1."""
    rr = pd.read_csv(proj_dir(p) / f"sra.junctions.{p}.ALL.RR.gz", sep="\t",
                     usecols=["chromosome", "start", "end", "strand", "annotated"],
                     dtype={"chromosome": str, "start": np.int64, "end": np.int64, "strand": str, "annotated": np.int8})
    rr.columns = ["chrom", "s", "e", "strand", "annotated"]
    rr["row"] = np.arange(len(rr))
    return rr


def read_ids(p):
    return pd.read_csv(proj_dir(p) / f"sra.junctions.{p}.ALL.ID.gz", sep="\t")["rail_id"].to_numpy()


def read_md(p):
    md = pd.read_csv(proj_dir(p) / f"sra.sra.{p}.MD.gz", sep="\t", dtype=str)
    md["rail_id"] = md["rail_id"].astype(np.int64)
    return md


def read_mm_rows(p, rows, chunksize=20_000_000):
    """Dense counts (len(rows) x n_samples) for the given 0-based junction rows, streamed from the MatrixMarket file."""
    rows = np.asarray(sorted(set(int(r) for r in rows)), dtype=np.int64)
    path = proj_dir(p) / f"sra.junctions.{p}.ALL.MM.gz"
    with gzip.open(path, "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        nrow, ncol, nnz = (int(x) for x in line.split())
        lut = np.full(nrow + 1, -1, dtype=np.int64)
        lut[rows + 1] = np.arange(len(rows))
        out = np.zeros((len(rows), ncol), dtype=np.float64)
        seen = 0
        for ch in pd.read_csv(fh, sep="\t", header=None, names=["r", "c", "v"], dtype=np.int64, chunksize=chunksize):
            seen += len(ch)
            k = lut[ch["r"].to_numpy()]
            m = k >= 0
            np.add.at(out, (k[m], ch["c"].to_numpy()[m] - 1), ch["v"].to_numpy()[m])
    if seen != nnz:
        raise RuntimeError(f"{path}: read {seen} entries, header says {nnz}")
    return rows, out


def junction_counts(p, J):
    """Numerator and denominator matrices for junctions J (DataFrame with chrom, s, e, strand) in project p.

    The denominator of a junction is the sum of reads over every junction (same chromosome and strand) that shares its
    donor or its acceptor, counting the junction itself once. Returns (J with column 'found', NUM, DEN, rail_ids)."""
    rr = read_rr(p)
    rr = rr[rr.strand.isin(["+", "-"])]
    key = J[["chrom", "s", "e", "strand"]].merge(rr, on=["chrom", "s", "e", "strand"], how="left")
    found = key.row.notna().to_numpy()
    L = rr.merge(J[["chrom", "strand", "s"]].drop_duplicates(), on=["chrom", "strand", "s"])
    R = rr.merge(J[["chrom", "strand", "e"]].drop_duplicates(), on=["chrom", "strand", "e"])
    need = np.unique(np.concatenate([L.row.to_numpy(), R.row.to_numpy()]))
    rows, M = read_mm_rows(p, need)
    pos = pd.Series(np.arange(len(rows)), index=rows)
    # incidence: target i -> rows sharing donor (left) or acceptor (right), union
    Jx = J[["chrom", "s", "e", "strand"]].reset_index(drop=True).assign(i=lambda d: np.arange(len(d)))
    a = Jx.merge(L[["chrom", "strand", "s", "row"]], on=["chrom", "strand", "s"])[["i", "row"]]
    b = Jx.merge(R[["chrom", "strand", "e", "row"]], on=["chrom", "strand", "e"])[["i", "row"]]
    ab = pd.concat([a, b]).drop_duplicates()
    inc = sp.csr_matrix((np.ones(len(ab)), (ab.i.to_numpy(), pos[ab.row.to_numpy()].to_numpy())),
                        shape=(len(Jx), len(rows)))
    DEN = np.asarray(inc @ M)
    NUM = np.zeros((len(Jx), M.shape[1]))
    fi = np.where(found)[0]
    NUM[fi] = M[pos[key.row.to_numpy()[fi].astype(np.int64)].to_numpy()]
    out = J.reset_index(drop=True).copy()
    out["found"] = found
    return out, NUM, DEN, read_ids(p)


def irls_binom(n, d, X, iters=50, tol=1e-9):
    """Logistic regression on counts (n successes of d) by IRLS. Returns beta, unscaled covariance, Pearson
    dispersion (floored at 1) and residual df. Quasi-binomial standard errors are sqrt(diag(cov) * phi)."""
    p0 = (n.sum() + 0.5) / (d.sum() + 1.0)
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(p0 / (1 - p0))
    for _ in range(iters):
        eta = X @ beta
        mu = np.clip(1 / (1 + np.exp(-eta)), 1e-10, 1 - 1e-10)
        w = d * mu * (1 - mu)
        z = eta + (n / d - mu) / (mu * (1 - mu))
        XtW = X.T * w
        nb = np.linalg.lstsq(XtW @ X, XtW @ z, rcond=None)[0]
        done = np.max(np.abs(nb - beta)) < tol
        beta = nb
        if done:
            break
    eta = X @ beta
    mu = np.clip(1 / (1 + np.exp(-eta)), 1e-10, 1 - 1e-10)
    w = d * mu * (1 - mu)
    cov = np.linalg.pinv((X.T * w) @ X)
    df = len(n) - X.shape[1]
    x2 = np.sum((n - d * mu) ** 2 / (d * mu * (1 - mu)))
    phi = max(1.0, x2 / max(df, 1))
    return beta, cov, phi, df


def two_group_logit(n, d, g):
    """Quasi-binomial test of a two-group difference in share. n, d per unit; g = 1 for the second group.
    Returns (difference in logit, standard error, two-sided p, residual df)."""
    X = np.column_stack([np.ones(len(n)), g.astype(float)])
    b, cov, phi, df = irls_binom(n.astype(float), d.astype(float), X)
    se = float(np.sqrt(cov[1, 1] * phi))
    t = b[1] / se
    return float(b[1]), se, float(2 * st.t.sf(abs(t), max(df, 1))), int(df)


def dersimonian_laird(y, se):
    """Random-effects meta-analysis. Returns (pooled estimate, its SE, two-sided p, tau^2, I^2)."""
    y, se = np.asarray(y, float), np.asarray(se, float)
    w = 1 / se ** 2
    fe = np.sum(w * y) / np.sum(w)
    q = np.sum(w * (y - fe) ** 2)
    k = len(y)
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (q - (k - 1)) / c) if c > 0 else 0.0
    wr = 1 / (se ** 2 + tau2)
    est = np.sum(wr * y) / np.sum(wr)
    sep = np.sqrt(1 / np.sum(wr))
    i2 = max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0
    return float(est), float(sep), float(2 * st.norm.sf(abs(est / sep))), float(tau2), float(i2)


def logit(x):
    x = np.asarray(x, float)
    return np.log(x / (1 - x))


def expit(x):
    return 1 / (1 + np.exp(-np.asarray(x, float)))


def gene_table():
    """Protein-coding and lncRNA gene spans and MANE Select introns from GENCODE v44."""
    genes, mane_ex = [], []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] == "gene":
                a = f[8]
                gt = a.split('gene_type "')[1].split('"')[0]
                if gt != "protein_coding":
                    continue
                genes.append((f[0], int(f[3]), int(f[4]), f[6], a.split('gene_name "')[1].split('"')[0],
                              a.split('gene_id "')[1].split('"')[0].split(".")[0]))
            elif f[2] == "exon" and 'tag "MANE_Select"' in f[8]:
                a = f[8]
                mane_ex.append((a.split('transcript_id "')[1].split('"')[0], f[0], int(f[3]), int(f[4]), f[6],
                                a.split('gene_name "')[1].split('"')[0]))
    G = pd.DataFrame(genes, columns=["chrom", "start", "end", "strand", "gene", "gene_id"])
    E = pd.DataFrame(mane_ex, columns=["tx", "chrom", "s", "e", "strand", "gene"]).sort_values(["tx", "s"])
    introns = []
    for tx, g in E.groupby("tx", sort=True):
        s, e = g.s.to_numpy(), g.e.to_numpy()
        for k in range(len(s) - 1):
            introns.append((g.chrom.iloc[0], e[k] + 1, s[k + 1] - 1, g.strand.iloc[0], g.gene.iloc[0]))
    I = pd.DataFrame(introns, columns=["chrom", "s", "e", "strand", "gene"]).drop_duplicates()
    return G, I


def assign_genes(J, G, I):
    """Gene of each junction: the protein-coding gene on the same strand whose MANE introns share the junction's donor
    or acceptor; failing that, the gene whose span contains the junction (ties: the shortest gene)."""
    don = pd.concat([I.assign(pos=np.where(I.strand == "+", I.s, I.e))[["chrom", "strand", "pos", "gene"]],
                     I.assign(pos=np.where(I.strand == "+", I.e, I.s))[["chrom", "strand", "pos", "gene"]]])
    Jx = J.reset_index(drop=True).assign(i=lambda d: np.arange(len(d)))
    hits = pd.concat([Jx.merge(don.rename(columns={"pos": "s"}), on=["chrom", "strand", "s"])[["i", "gene"]],
                      Jx.merge(don.rename(columns={"pos": "e"}), on=["chrom", "strand", "e"])[["i", "gene"]]])
    hits = hits.drop_duplicates().sort_values(["i", "gene"]).drop_duplicates("i")
    gene = pd.Series(index=Jx.i, dtype=object)
    gene.loc[hits.i.to_numpy()] = hits.gene.to_numpy()
    rest = Jx[gene.isna().to_numpy()]
    if len(rest):
        Gs = G.assign(len=G.end - G.start)
        for (c, s_), g in rest.groupby(["chrom", "strand"]):
            gg = Gs[(Gs.chrom == c) & (Gs.strand == s_)].sort_values("len")
            if gg.empty:
                continue
            for r in g.itertuples():
                m = gg[(gg.start <= r.s) & (gg.end >= r.e)]
                if len(m):
                    gene.loc[r.i] = m.gene.iloc[0]
    out = J.reset_index(drop=True).copy()
    out["gene"] = gene.to_numpy()
    return out


def jid(df):
    return df.chrom + ":" + df.s.astype(str) + "-" + df.e.astype(str) + ":" + df.strand


MIN_DEN = 20          # lines enter a junction's fit if its share denominator has at least this many reads
MAX_BETA = 10         # fits with |beta| above this did not converge (separation); they are dropped and counted


def ccle_design(genes=None):
    """CCLE lines matched to DepMap, with the covariates of the copy-number model (copy number of all genes, or only
    of `genes` if given, which keeps memory low).

    Returns a dict: J (jid, gene, set per junction row of the counts file), NUM and DEN (junctions x lines), mids
    (DepMap ModelIDs), lin (lineage group; lineages with < 10 lines pooled as 'other'), base (intercept, lineage
    dummies, NMD index, ploidy), cnd (log2 copy ratio clipped to 0.25-4 and centred within lineage; lines x genes),
    ratio (linear copy ratio), gchr (gene -> chromosome) and G (GENCODE protein-coding gene table)."""
    P = "SRP186687"
    z = np.load(BIG / "counts" / f"{P}.npz", allow_pickle=False)
    md = read_md(P)[["rail_id", "sample_title"]]
    model = pd.read_csv(DEPMAP / "Model.csv", usecols=["ModelID", "CCLEName", "OncotreeLineage"])
    c2m = dict(zip(model.CCLEName.astype(str), model.ModelID))
    runs = pd.DataFrame({"rail_id": z["rail_id"], "col": np.arange(len(z["rail_id"]))}).merge(md, on="rail_id", how="left")
    runs["ModelID"] = runs.sample_title.map(c2m)
    J = pd.DataFrame({"jid": z["jid"]})
    T = pd.read_csv(RES / "nmd_junctions.tsv", sep="\t")
    T["jid"] = jid(T)
    J = J.merge(T[["jid", "gene", "set"]], on="jid", how="left")
    J.loc[J.set.isna(), ["gene", "set"]] = ["SON", "SON"]
    usecols = None
    if genes is not None:
        hdr = pd.read_csv(DEPMAP / "OmicsCNGene.csv", nrows=0).columns
        usecols = [hdr[0]] + [c for c in hdr[1:] if c.split(" (")[0] in set(genes)]
    cn = pd.read_csv(DEPMAP / "OmicsCNGene.csv", index_col=0, usecols=usecols)
    cn.columns = [c.split(" (")[0] for c in cn.columns]
    cn = cn.loc[:, ~cn.columns.duplicated()]
    sig = pd.read_csv(DEPMAP / "OmicsSignatures.csv", index_col=0)
    runs = runs[runs.ModelID.notna() & runs.ModelID.isin(cn.index) & runs.ModelID.isin(sig.index)]
    runs = runs.sort_values("rail_id").drop_duplicates("ModelID").reset_index(drop=True)
    cols = runs.col.to_numpy()
    mids = runs.ModelID.to_numpy()
    lin = pd.Series(mids).map(dict(zip(model.ModelID, model.OncotreeLineage.fillna("NA"))))
    vc = lin.value_counts()
    lin = lin.where(lin.map(vc) >= 10, "other").to_numpy()
    LD = pd.get_dummies(pd.Series(lin), drop_first=True).to_numpy(float)
    ploidy = sig.loc[mids, "Ploidy"].to_numpy(float)
    G, _ = gene_table()
    gchr = dict(zip(G.gene, G.chrom))
    cn = cn.loc[mids, [g for g in cn.columns if g in gchr]]
    cnd = np.log2(cn.clip(0.25, 4)).groupby(lin).transform(lambda x: x - x.mean())
    NUM = z["NUM"][:, cols].astype(float)
    DEN = z["DEN"][:, cols].astype(float)
    nse = (J.set == "NSE").to_numpy()
    okd = DEN[nse] >= MIN_DEN
    pooled = (np.where(okd, NUM[nse], 0).sum(0) + 0.5) / (np.where(okd, DEN[nse], 0).sum(0) + 1)
    nmdi = pd.Series(np.log(pooled / (1 - pooled))).groupby(lin).transform(lambda x: x - x.mean()).to_numpy()
    base = np.column_stack([np.ones(len(mids)), LD, nmdi, ploidy])
    return dict(J=J, NUM=NUM, DEN=DEN, mids=mids, lin=lin, base=base, nmdi=nmdi, ploidy=ploidy, cnd=cnd, ratio=cn,
                gchr=gchr, G=G)


def fit_cn(n, d, base, xs, rows=None, min_lines=100, min_reads=20):
    """Quasi-binomial fit of a junction's share on the base covariates plus the copy-number columns xs (a list of
    arrays over lines), over lines with denominator >= MIN_DEN (and in `rows` if given). Returns (betas, ts, n_lines)
    for the xs terms, or None if too few lines or reads."""
    m = (d >= MIN_DEN) & np.isfinite(base).all(1) & np.all([np.isfinite(x) for x in xs], axis=0)
    if rows is not None:
        m &= rows
    if m.sum() < min_lines or n[m].sum() < min_reads:
        return None
    k = len(xs)
    X = np.column_stack([base[m]] + [x[m] for x in xs])
    keep = X.std(0) > 0
    keep[0] = True
    keep[-k:] = True
    X = X[:, keep]
    b, cov, phi, df = irls_binom(n[m], d[m], X)
    se = np.sqrt(np.diag(cov)[-k:] * phi)
    return b[-k:], b[-k:] / se, int(m.sum())
