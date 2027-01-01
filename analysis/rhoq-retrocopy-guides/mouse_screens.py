"""Scaled gene scores from genome-wide mouse CRISPR knockout screens in BioGRID ORCS 2.0.19.

Each screen is scaled so that 0 = median of mouse one-to-one orthologs (MGI) of DepMap's nonessential control
genes and 1 = median of orthologs of DepMap's common essential control genes; higher means more depletion. The
score column used is the screen's effect-size column where one exists; the JM8.F6 screens report only a MaGeCK
p-value-like score, which is used as -log10(score). Ba/F3 has four screens, averaged; each Lawson et al. line has two
time points, and the later one is used. Recall = fraction of essential controls above the 95th percentile of the
nonessential controls (per line, the mean over the screens used).

Inclusion rule for SCREENS: genome-wide CRISPRn screens of mouse cells in vitro in BioGRID ORCS 2.0.19, negative
selection for proliferation or survival, untreated, with gene-level scores reported for all genes (hit-only screens are
left out). Screen 2469 (Al Khazal 2025, immortalized chromaffin cells) is left out: its log2 fold changes are identical,
gene for gene, to those of screen 2920 (Al Khazal 2026), which ORCS lists with an Sdhb-knockout query condition and
scores growth of the Sdhb-deficient cells relative to expectation, so it compares two genetic backgrounds and does not
measure depletion. left_out() checks this and the behaviour of the essential controls in both (see README).
"""
import tarfile

import numpy as np
import pandas as pd

# screen id: (line, lab, score column, kind, sign, time point [0 = only/replicate, 1 = early, 2 = late])
SCREENS = {
    1259: ("RenCa", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 1),
    1260: ("RenCa", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 2),
    1261: ("4T1", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 1),
    1262: ("4T1", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 2),
    1263: ("CT26", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 1),
    1264: ("CT26", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 2),
    1265: ("EMT6", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 1),
    1266: ("EMT6", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 2),
    1267: ("MC38-OVA", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 1),
    1268: ("MC38-OVA", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 2),
    1269: ("B16-MO4", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 1),
    1270: ("B16-MO4", "Lawson 2020", "SCORE.1", "BAGEL Bayes factor", 1, 2),
    81: ("Ba/F3", "Wang 2017", "SCORE.1", "CRISPR score", -1, 0),
    82: ("Ba/F3", "Wang 2017", "SCORE.1", "CRISPR score", -1, 0),
    83: ("Ba/F3", "Wang 2017", "SCORE.1", "CRISPR score", -1, 0),
    84: ("Ba/F3", "Wang 2017", "SCORE.1", "CRISPR score", -1, 0),
    345: ("NIH 3T3", "Breslow 2018", "SCORE.2", "CasTLE effect", -1, 0),
    578: ("JM8.F6", "Tzelepis 2016", "SCORE.1", "-log10 MaGeCK score", 1, 0),
    579: ("JM8.F6", "Tzelepis 2016", "SCORE.1", "-log10 MaGeCK score", 1, 0),
    1483: ("Treg", "Loo 2020", "SCORE.3", "log2 fold change", -1, 0),
    2477: ("R1 ESC", "Ruan 2023", "SCORE.5", "log2 fold change", -1, 0),
    2488: ("YUMM1.7", "Uijttewaal 2024", "SCORE.1", "log2 fold change", -1, 0),
}
FDR_COL = {578: "SCORE.2", 579: "SCORE.2"}
# screens checked and left out: screen id -> (line, source, log2 fold change column)
LEFT_OUT = {
    2469: ("imCC", "Al Khazal 2025 (preprint)", "SCORE.3"),
    2920: ("imCC, Sdhb knockout query", "Al Khazal 2026", "SCORE.1"),
}


def one_to_one(hom_path):
    """Human Entrez -> mouse Entrez for MGI classes with exactly one human and one mouse gene (human genes listed in
    more than one class are dropped)."""
    hom = pd.read_csv(hom_path, sep="\t", dtype=str)
    hom.columns = [c.strip() for c in hom.columns]
    org = np.where(hom["NCBI Taxon ID"] == "9606", "h", np.where(hom["NCBI Taxon ID"] == "10090", "m", "x"))
    hom["org"] = org
    cnt = hom.groupby(["DB Class Key", "org"]).size().unstack(fill_value=0)
    one = cnt.index[(cnt.get("h", 0) == 1) & (cnt.get("m", 0) == 1)]
    hh = hom[hom["DB Class Key"].isin(one)]
    h = hh[hh.org == "h"].set_index("DB Class Key")["EntrezGene ID"]
    m = hh[hh.org == "m"].set_index("DB Class Key")["EntrezGene ID"]
    s = pd.Series(m.reindex(h.index).values, index=h.values).dropna()
    return s[~s.index.duplicated(keep=False)]  # a human gene in two classes is not one-to-one


def score_genes(tar_path, hom_path, ref_e_path, ref_n_path, targets):
    """targets: dict name -> mouse Entrez id (str). Returns per-screen table and per-line table."""
    h2m = one_to_one(hom_path)
    ent = lambda p: set(pd.read_csv(p).iloc[:, 0].str.extract(r"\((\d+)\)")[0])
    E = set(h2m.reindex(list(ent(ref_e_path))).dropna())
    N = set(h2m.reindex(list(ent(ref_n_path))).dropna())
    want = {f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt": sid for sid in SCREENS}
    tables = {}
    with tarfile.open(tar_path, "r:gz") as tf:  # one pass through the archive
        for mem in tf:
            if mem.name in want:
                tables[want[mem.name]] = pd.read_csv(tf.extractfile(mem), sep="\t", dtype=str)
    missing = set(SCREENS) - set(tables)
    if missing:
        raise RuntimeError(f"screens missing from {tar_path}: {sorted(missing)}")
    recs = []
    for sid, (line, lab, col, kind, sign, tp) in SCREENS.items():
        x = tables[sid].copy()
        x.columns = [c.lstrip("#") for c in x.columns]
        s = pd.to_numeric(x[col], errors="coerce")
        if kind.startswith("-log10"):
            s = -np.log10(s.clip(lower=1e-300))
        x["s"] = sign * s
        xs = x.dropna(subset=["s"]).groupby("IDENTIFIER_ID").s.mean()
        e, n = xs[xs.index.isin(E)], xs[xs.index.isin(N)]
        mE, mN = e.median(), n.median()
        sc = (xs - mN) / (mE - mN)
        thr = sc[sc.index.isin(N)].quantile(0.95)
        rec = dict(screen=sid, line=line, lab=lab, score=kind, time_point=tp, n_ess=len(e), n_non=len(n),
                   recall=float((sc[sc.index.isin(E)] > thr).mean()), threshold95=thr)
        fdr = None
        if sid in FDR_COL:
            fdr = pd.to_numeric(x[FDR_COL[sid]], errors="coerce")
            fdr = pd.Series(fdr.values, index=x.IDENTIFIER_ID).groupby(level=0).min()
        for name, me in targets.items():
            rec[name] = sc.get(me, np.nan)
            rec[f"{name}_above95"] = bool(sc.get(me, np.nan) > thr) if me in sc.index else None
            if fdr is not None:
                rec[f"{name}_fdr"] = fdr.get(me, np.nan)
        recs.append(rec)
    R = pd.DataFrame(recs)
    # per line: later time point for Lawson lines, mean over replicate screens otherwise
    lines = []
    for line, g in R.groupby("line", sort=False):
        if (g.time_point > 0).any():
            g = g[g.time_point == g.time_point.max()]
        rec = dict(line=line, lab=g.lab.iloc[0], score=g.score.iloc[0], n_screens=len(g), recall=g.recall.mean())
        for name in targets:
            rec[name] = g[name].mean()
            rec[f"{name}_above95_any"] = bool(g[f"{name}_above95"].fillna(False).any())
            if f"{name}_fdr" in g:
                rec[f"{name}_fdr_min"] = g[f"{name}_fdr"].min()
        lines.append(rec)
    return R, pd.DataFrame(lines)


def left_out(tar_path, hom_path, ref_e_path, ref_n_path, target):
    """Essential and nonessential controls in the LEFT_OUT screens, on their raw log2 fold change (negative = depleted).

    Per screen: median log2 fold change of the mouse orthologs of DepMap's essential and nonessential controls, the
    share of essential controls below the 5th percentile of nonessential controls (depletion recall, comparable to the
    recall of the screens used), the target's log2 fold change, and the share of genes whose value is identical in the
    first listed screen."""
    h2m = one_to_one(hom_path)
    ent = lambda p: set(pd.read_csv(p).iloc[:, 0].str.extract(r"\((\d+)\)")[0])
    E = set(h2m.reindex(list(ent(ref_e_path))).dropna())
    N = set(h2m.reindex(list(ent(ref_n_path))).dropna())
    want = {f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt": sid for sid in LEFT_OUT}
    tables = {}
    with tarfile.open(tar_path, "r:gz") as tf:
        for mem in tf:
            if mem.name in want:
                tables[want[mem.name]] = pd.read_csv(tf.extractfile(mem), sep="\t", dtype=str)
    missing = set(LEFT_OUT) - set(tables)
    if missing:
        raise RuntimeError(f"screens missing from {tar_path}: {sorted(missing)}")
    lfc = {}
    for sid, (line, src, col) in LEFT_OUT.items():
        x = tables[sid].copy()
        x.columns = [c.lstrip("#") for c in x.columns]
        lfc[sid] = pd.Series(pd.to_numeric(x[col], errors="coerce").values, index=x.IDENTIFIER_ID).dropna() \
            .groupby(level=0).mean()
    first = next(iter(LEFT_OUT))
    recs = []
    for sid, (line, src, col) in LEFT_OUT.items():
        s = lfc[sid]
        e, n = s[s.index.isin(E)], s[s.index.isin(N)]
        both = s.index.intersection(lfc[first].index)
        recs.append(dict(screen=sid, line=line, source=src, column=col, n_genes=len(s), n_ess=len(e), n_non=len(n),
                         median_lfc_ess=e.median(), median_lfc_non=n.median(),
                         depletion_recall=float((e < n.quantile(0.05)).mean()), target_lfc=s.get(target, np.nan),
                         n_shared_with_first=len(both),
                         share_identical_to_first=float((s.loc[both] == lfc[first].loc[both]).mean())))
    return pd.DataFrame(recs)
