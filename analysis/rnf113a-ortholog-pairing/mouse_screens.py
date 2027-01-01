"""Scaled gene scores from genome-wide mouse CRISPR knockout screens in BioGRID ORCS 2.0.19.

Screens used: every mouse screen in the ORCS 2.0.19 index that is a pooled knockout screen with full gene scores
available (FULL_SIZE_AVAILABLE = Yes), covers the genome (about 19,000 genes or more), scores negative selection on
cell proliferation in vitro, and adds no treatment beyond standard culture (interleukin 3 for Ba/F3, LIF and serum for
R1 embryonic stem cells). That gives the 22 screens below. Untreated proliferation screens that report hits only
(FULL_SIZE_AVAILABLE = No; screens 684, 685, 1714, 1716, 2551, 2552) cannot be scaled and are not used. One screen
otherwise meets the rule: 2469 (Al Khazal 2025, immortalized chromaffin cells, phenotype "viability", positive and
negative selection). It is left out because it recovers few essential genes on the same scale; excluded_recall()
scores that recall, written to results/mouse_screens_excluded.tsv. The positive-selection arm of Loo 2020 (1484) and
the in vivo YUMM1.7 screens are not proliferation screens in culture.

Each screen is scaled so that 0 = median of mouse one-to-one orthologues (MGI) of DepMap's nonessential control
genes and 1 = median of orthologues of DepMap's common essential control genes; higher means more depletion. The
score column used is the screen's effect-size column where one exists; the JM8.F6 screens report only a MaGeCK
p-value-like score, which is used as -log10(score). Ba/F3 has four screens, averaged; each Lawson et al. line has two
time points, and the later one is used. Recall = fraction of essential controls above the 95th percentile of the
nonessential controls.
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


def controls(hom_path, ref_e_path, ref_n_path):
    """Mouse Entrez ids of MGI one-to-one orthologues of DepMap's common essential (E) and nonessential (N) controls."""
    h2m = one_to_one(hom_path)
    ent = lambda p: set(pd.read_csv(p).iloc[:, 0].str.extract(r"\((\d+)\)")[0])
    return set(h2m.reindex(list(ent(ref_e_path))).dropna()), set(h2m.reindex(list(ent(ref_n_path))).dropna())


def scale_screen(x, col, kind, sign, E, N):
    """Scale one screen table: 0 = median nonessential, 1 = median essential; returns scores, 95th percentile of the
    nonessentials, and the essential and nonessential raw scores."""
    s = pd.to_numeric(x[col], errors="coerce")
    if kind.startswith("-log10"):
        s = -np.log10(s.clip(lower=1e-300))
    x = x.assign(s=sign * s)
    xs = x.dropna(subset=["s"]).groupby("IDENTIFIER_ID").s.mean()
    e, n = xs[xs.index.isin(E)], xs[xs.index.isin(N)]
    mE, mN = e.median(), n.median()
    sc = (xs - mN) / (mE - mN)
    thr = sc[sc.index.isin(N)].quantile(0.95)
    return sc, thr, e, n


# screens that meet the selection rule but are not used: id -> (line, lab, [(score column, kind, sign), ...])
EXCLUDED = {2469: ("imCC", "Al Khazal 2025", [("SCORE.3", "log2 fold change", -1),
                                              ("SCORE.4", "-log10 MaGeCK negative score", 1)])}


def excluded_recall(tar_path, hom_path, ref_e_path, ref_n_path):
    """Essential-gene recall of the excluded screens, scaled exactly as the screens used."""
    E, N = controls(hom_path, ref_e_path, ref_n_path)
    want = {f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt": sid for sid in EXCLUDED}
    tables = {}
    with tarfile.open(tar_path, "r:gz") as tf:
        for mem in tf:
            if mem.name in want:
                tables[want[mem.name]] = pd.read_csv(tf.extractfile(mem), sep="\t", dtype=str)
    missing = set(EXCLUDED) - set(tables)
    if missing:
        raise RuntimeError(f"screens missing from {tar_path}: {sorted(missing)}")
    recs = []
    for sid, (line, lab, cols) in EXCLUDED.items():
        x = tables[sid].copy()
        x.columns = [c.lstrip("#") for c in x.columns]
        for col, kind, sign in cols:
            sc, thr, e, n = scale_screen(x, col, kind, sign, E, N)
            recs.append(dict(screen=sid, line=line, lab=lab, score=kind, n_ess=len(e), n_non=len(n),
                             recall=float((sc[sc.index.isin(E)] > thr).mean()), threshold95=thr))
    return pd.DataFrame(recs)


def score_genes(tar_path, hom_path, ref_e_path, ref_n_path, targets):
    """targets: dict name -> mouse Entrez id (str). Returns per-screen table and per-line table."""
    E, N = controls(hom_path, ref_e_path, ref_n_path)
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
        sc, thr, e, n = scale_screen(x, col, kind, sign, E, N)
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
            rec[name] = g[name].mean()  # over the screens that score the gene; how many is recorded next
            rec[f"{name}_n_screens"] = int(g[name].notna().sum())
            rec[f"{name}_above95_any"] = bool(g[f"{name}_above95"].fillna(False).any())
            if f"{name}_fdr" in g:
                rec[f"{name}_fdr_min"] = g[f"{name}_fdr"].min()
        lines.append(rec)
    return R, pd.DataFrame(lines)
