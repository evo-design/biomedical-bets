"""Step 06. In primary tumours (TCGA), does SON's poison-exon share follow SON copy number?

Data: recount3 TCGA junction counts through Snaptron (tcgav2; every junction overlapping each target junction, per
sample), Snaptron tcgav2 sample metadata, and from the PanCanAtlas: GISTIC2 gene-level copy number, ABSOLUTE purity and
arm-level calls. The GISTIC2 gene table is linear, in units of copy number minus 2 (GISTIC2 documentation; its values are
capped at 3.66 and -1.29, the linear forms of +1.5 and -1.5 log2 units), so it is converted to a log2 copy ratio,
log2(1 + x / 2), and slopes are per doubling of copy number, as in the cell-line model.

Share of a target junction = its reads / reads of every junction on the same strand that shares its donor or its
acceptor (as in the cell-line analysis). Tumours: primary tumour samples (TCGA sample type 01, or 03 for blood
cancers), one per patient (first barcode in sort order), with copy number and purity, a share denominator of at least
20 reads, in cancer types with at least 20 such tumours.

Model per target: quasi-binomial GLM of the share on the gene's own copy number, with cancer-type fixed effects and
purity (IRLS, Pearson dispersion floored at 1, Wald t). Null: the same model with the copy number of each of 300
random genes on other chromosomes (seeded). A target passes if its slope is positive, t > 3 and t exceeds the null's
99th percentile. Targets: SON's exit junction and the best CCLE poison junction of each testable splicing-factor
control (tcga_targets.tsv; checked against results/ccle_sr_controls.tsv).
SON only: shares by chromosome 21q arm call (gain, neutral, loss), the arm terms within cancer type, and the copy-number
model without the purity term.

Outputs: results/tcga_targets.tsv, results/tcga_son_tumours.tsv, results/tcga_null_t.tsv
"""
import numpy as np
import pandas as pd

from common import BIG, HERE, RES, irls_binom

SEED = 20261224
N_NULL = 300
MIN_DEN, MIN_TYPE = 20, 20


def snaptron_counts(path, chrom, s, e, strand, rails):
    """Per-sample count of junction (s, e) and its union denominator, from a Snaptron region file."""
    sn = pd.read_csv(path, sep="\t", usecols=["chromosome", "start", "end", "strand", "samples"],
                     dtype={"chromosome": str, "start": np.int64, "end": np.int64, "strand": str, "samples": str})
    sn = sn[(sn.chromosome == chrom) & (sn.strand == strand) & ((sn.start == s) | (sn.end == e))]
    if not ((sn.start == s) & (sn.end == e)).any():
        raise RuntimeError(f"{path}: target junction {chrom}:{s}-{e} not found")
    pos = pd.Series(np.arange(len(rails)), index=rails)
    num, den = np.zeros(len(rails)), np.zeros(len(rails))
    for r in sn.itertuples():
        pairs = [x.split(":") for x in r.samples.strip(",").split(",") if x]
        rid = np.array([int(a) for a, _ in pairs])
        cnt = np.array([float(b) for _, b in pairs])
        ok = np.isin(rid, pos.index)
        idx = pos[rid[ok]].to_numpy()
        np.add.at(den, idx, cnt[ok])
        if r.start == s and r.end == e:
            np.add.at(num, idx, cnt[ok])
    return num, den


def glm_t(n, d, X):
    b, cov, phi, df = irls_binom(n, d, X)
    se = np.sqrt(cov[-1, -1] * phi)
    return float(b[-1]), float(se), float(b[-1] / se)


def design(types, purity, x):
    T = pd.get_dummies(pd.Series(types), drop_first=True).to_numpy(float)
    return np.column_stack([np.ones(len(x)), T, purity, x])


def main():
    targets = pd.read_csv(HERE / "tcga_targets.tsv", sep="\t")
    sr = pd.read_csv(RES / "ccle_sr_controls.tsv", sep="\t")
    sr_map = dict(zip(sr.gene, sr.jid))
    for r in targets[targets.name != "SON_exit"].itertuples():
        if sr_map.get(r.gene) != r.jid:
            raise RuntimeError(f"tcga_targets.tsv {r.gene} {r.jid} differs from the CCLE best junction {sr_map.get(r.gene)}")
    if set(sr.gene) != set(targets.gene) - {"SON"}:
        raise RuntimeError("tcga_targets.tsv controls differ from results/ccle_sr_controls.tsv")
    sm = pd.read_csv(BIG / "snaptron" / "tcgav2_samples.tsv", sep="\t", dtype=str,
                     usecols=["rail_id", "tcga_barcode", "gdc_cases.project.project_id"])
    sm.columns = ["rail_id", "barcode", "project"]
    sm["rail_id"] = sm.rail_id.astype(np.int64)
    sm["code"] = sm.barcode.str[13:15]
    sm = sm[sm.code.isin(["01", "03"])].copy()
    sm["patient"] = sm.barcode.str[:12]
    sm["sample15"] = sm.barcode.str[:15]
    sm = sm.sort_values("barcode").drop_duplicates("patient").reset_index(drop=True)
    # purity, arm calls
    ab = pd.read_csv(BIG / "tcga" / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
    pur = ab.drop_duplicates("array").set_index("array")["purity"]
    arm = pd.read_csv(BIG / "tcga" / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt", sep="\t")
    arm = arm.drop_duplicates("Sample").set_index("Sample")["21 (21q)"]
    # copy number: target genes and random null genes (GISTIC2 gene table, streamed)
    fn = BIG / "tcga" / "all_data_by_genes_whitelisted.tsv"
    syms, chroms = [], []
    with open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            a = line.split("\t", 3)
            syms.append(a[0])
            m = pd.Series([a[2]]).str.extract(r"^(\d+|X|Y)")[0].iat[0]
            chroms.append(m if isinstance(m, str) else "NA")
    chroms = np.array(chroms)
    need = set(targets.gene)
    rng = np.random.default_rng(SEED)
    pool = [i for i, (g, c) in enumerate(zip(syms, chroms)) if c not in ("X", "Y", "NA") and g not in need]
    null_idx = set(int(i) for i in rng.choice(pool, N_NULL, replace=False))
    keep = {i for i, g in enumerate(syms) if g in need} | null_idx
    cn = {}
    with open(fn) as fh:
        fh.readline()
        for i, line in enumerate(fh):
            if i in keep:
                a = line.rstrip("\n").split("\t")
                cn[a[0]] = np.array(a[3:], dtype=float)
    CN = pd.DataFrame(cn, index=[h[:15] for h in hdr[3:]])
    CN = CN[~CN.index.duplicated()]
    if CN.min().min() <= -2:
        raise RuntimeError("GISTIC2 values at or below -2 cannot be copy number minus 2")
    CN = np.log2(1 + CN / 2)   # copy number minus 2 (linear) -> log2 copy ratio
    gchr = dict(zip(syms, chroms))
    null_genes = sorted(syms[i] for i in null_idx)
    sm = sm[sm.sample15.isin(CN.index) & sm.sample15.isin(pur.index)].reset_index(drop=True)
    sm["purity"] = pur.reindex(sm.sample15).to_numpy()
    sm = sm[sm.purity.notna()].reset_index(drop=True)
    print(f"primary tumours with copy number and purity: {len(sm)}", flush=True)
    rails = sm.rail_id.to_numpy()
    out, nulls = [], []
    for r in targets.itertuples():
        chrom, rng_, strand = r.jid.split(":")
        s, e = (int(v) for v in rng_.split("-"))
        num, den = snaptron_counts(BIG / "snaptron" / f"tcgav2_{r.name}.tsv", chrom, s, e, strand, rails)
        d = sm.assign(n=num, d=den)
        if r.gene not in CN.columns:
            print(f"WARNING: {r.gene} has no GISTIC copy number; skipped", flush=True)
            continue
        d["cn"] = CN.loc[d.sample15, r.gene].to_numpy()
        d = d[(d.d >= MIN_DEN) & d.cn.notna()]
        vc = d.project.value_counts()
        d = d[d.project.isin(vc[vc >= MIN_TYPE].index)].reset_index(drop=True)
        X = design(d.project, d.purity.to_numpy(), d.cn.to_numpy())
        b, se, t = glm_t(d.n.to_numpy(), d.d.to_numpy(), X)
        nt = []
        for g in null_genes:
            if gchr[g] == gchr[r.gene]:
                continue
            x = CN.loc[d.sample15, g].to_numpy()
            ok = np.isfinite(x)
            Xn = design(d.project[ok], d.purity.to_numpy()[ok], x[ok])
            nt.append(glm_t(d.n.to_numpy()[ok], d.d.to_numpy()[ok], Xn)[2])
            nulls.append(dict(target=r.name, null_gene=g, t=nt[-1]))
        nt = np.array(nt)
        res = dict(target=r.name, gene=r.gene, jid=r.jid, n_tumours=len(d), n_types=d.project.nunique(),
                   pooled_share=d.n.sum() / d.d.sum(), beta=b, se=se, t=t, null_n=len(nt),
                   null_p99=float(np.percentile(nt, 99)), null_sd=float(nt.std()),
                   emp_p=float((1 + (nt >= t).sum()) / (1 + len(nt))))
        res["passes"] = bool(b > 0 and t > 3 and t > res["null_p99"])
        if r.name == "SON_exit":
            Xp = np.column_stack([np.delete(X, X.shape[1] - 2, axis=1)])  # drop purity
            res["t_without_purity"] = glm_t(d.n.to_numpy(), d.d.to_numpy(), Xp)[2]
            d["arm21q"] = arm.reindex(d.sample15).to_numpy()
            for lab, v in (("gain", 1), ("neutral", 0), ("loss", -1)):
                x = d[d.arm21q == v]
                res[f"arm_{lab}_n"] = len(x)
                res[f"arm_{lab}_share"] = x.n.sum() / x.d.sum()
            for lab, v in (("gain", 1), ("loss", -1)):
                x = d[d.arm21q.isin([0, v])].reset_index(drop=True)
                Xa = design(x.project, x.purity.to_numpy(), (x.arm21q == v).to_numpy(float))
                ba, sa, ta = glm_t(x.n.to_numpy(), x.d.to_numpy(), Xa)
                res[f"arm_{lab}_dlogit"], res[f"arm_{lab}_t"] = ba, ta
            d[["barcode", "project", "purity", "cn", "arm21q", "n", "d"]].sort_values("barcode").to_csv(
                RES / "tcga_son_tumours.tsv", sep="\t", index=False, float_format="%.6g")
        print(res, flush=True)
        out.append(res)
    pd.DataFrame(out).to_csv(RES / "tcga_targets.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(nulls).to_csv(RES / "tcga_null_t.tsv", sep="\t", index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
