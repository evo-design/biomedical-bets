#!/usr/bin/env python3
"""Compare FIGNL1, NBN, MRN, RNase H, and Ku knockout fitness across mouse and human CRISPR platforms.

Every screen is placed on a common scale where the median Achilles nonessential control gene scores 0 and the median
Achilles common-essential control gene scores 1 (threshold >= 0.5 for fitness dependency), after mapping mouse genes
to human through MGI one-to-one homology classes.

Writes sorted deterministic tables into results/.
"""
import re
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from common import DATA, ORCS, RES, THRESH, GENES, MOUSE_SYMS, MOUSE_SCREENS, HUMAN_TKO

RES.mkdir(exist_ok=True)
DM = DATA / "depmap24q4"


def ensure_orcs_extracted():
    """Extract only the required screen tables from the BioGRID ORCS archives."""
    for sp, ids in [("mus_musculus", sorted(MOUSE_SCREENS)), ("homo_sapiens", sorted(HUMAN_TKO))]:
        outdir = ORCS / sp
        outdir.mkdir(parents=True, exist_ok=True)
        missing = [
            f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt"
            for sid in ids
            if not (outdir / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt").is_file()
        ]
        if missing:
            tar_path = DATA / "orcs" / f"BIOGRID-ORCS-ALL-{sp}-2.0.19.screens.tar.gz"
            subprocess.run(["tar", "-xzf", str(tar_path), "-C", str(outdir), *missing], check=True)


def parse_entrez(s):
    m = re.search(r"\((\d+)\)", str(s))
    return int(m.group(1)) if m else None


def scale_series(s, ref_e, ref_n):
    s = s.dropna()
    e = s[s.index.isin(ref_e)]
    n = s[s.index.isin(ref_n)]
    if len(e) < 50 or len(n) < 50:
        raise RuntimeError(f"too few reference genes: {len(e)}, {len(n)}")
    me, mn = float(e.median()), float(n.median())
    sc = (s - mn) / (me - mn)
    return sc, len(e), len(n), me, mn


def read_orcs_screen(species, sid, col, transform=None):
    path = ORCS / species / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt"
    df = pd.read_csv(path, sep="\t", dtype=str)
    df = df[df["IDENTIFIER_TYPE"] == "ENTREZ_GENE"]
    ok = df["IDENTIFIER_ID"].str.fullmatch(r"\d+")
    df = df[ok]
    vals = pd.to_numeric(df[col], errors="coerce")
    ent = df["IDENTIFIER_ID"].astype(int)
    s = pd.Series(vals.values, index=ent)
    s = s[~s.index.duplicated()].dropna()
    if transform == "neglog10":
        s = -np.log10(s.clip(lower=1e-300))
    sym = pd.Series(df["OFFICIAL_SYMBOL"].values, index=ent)
    sym = sym[~sym.index.duplicated()]
    ali = pd.Series(df["ALIASES"].fillna("").values, index=ent)
    ali = ali[~ali.index.duplicated()]
    return s, sym, ali


def read_selected_csv(path, keep_cols):
    hdr = pd.read_csv(path, nrows=0).columns.tolist()
    idx_col = hdr[0]
    cols = [idx_col] + [c for c in hdr[1:] if c in keep_cols]
    df = pd.read_csv(path, usecols=cols, index_col=0)
    return df


def main():
    ensure_orcs_extracted()

    # 1. MGI one-to-one human-mouse homology classes
    hom = pd.read_csv(DATA / "mgi/HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
    hom.columns = [c.strip() for c in hom.columns]
    hom = hom[hom["NCBI Taxon ID"].isin(["9606", "10090"])]
    cnt = hom.groupby(["DB Class Key", "NCBI Taxon ID"]).size().unstack(fill_value=0)
    one = cnt[(cnt.get("9606", 0) == 1) & (cnt.get("10090", 0) == 1)].index
    h1 = hom[hom["DB Class Key"].isin(one)]
    hh = h1[h1["NCBI Taxon ID"] == "9606"].set_index("DB Class Key")
    mm = h1[h1["NCBI Taxon ID"] == "10090"].set_index("DB Class Key")
    orth = pd.DataFrame({
        "hsym": hh.loc[one, "Symbol"].values,
        "hent": hh.loc[one, "EntrezGene ID"].astype(int).values,
        "msym": mm.loc[one, "Symbol"].values,
        "ment": mm.loc[one, "EntrezGene ID"].astype(int).values,
    })
    assert len(orth) > 15000, f"orthology table unexpectedly small: {len(orth)}"
    h2m = dict(zip(orth["hent"], orth["ment"]))
    m2h = dict(zip(orth["ment"], orth["hent"]))
    h2sym = dict(zip(orth["hent"], orth["hsym"]))
    msym2ent = hom[hom["NCBI Taxon ID"] == "10090"].drop_duplicates("Symbol").set_index("Symbol")["EntrezGene ID"].astype(int).to_dict()

    # Achilles control sets
    ref_e_cols = set(pd.read_csv(DM / "AchillesCommonEssentialControls.csv")["Gene"])
    ref_n_cols = set(pd.read_csv(DM / "AchillesNonessentialControls.csv")["Gene"])
    ref_e_h = {parse_entrez(x) for x in ref_e_cols}
    ref_n_h = {parse_entrez(x) for x in ref_n_cols}
    ref_e_hsym = {x.split(" (")[0] for x in ref_e_cols}
    ref_n_hsym = {x.split(" (")[0] for x in ref_n_cols}
    ref_e_m = {h2m[x] for x in ref_e_h if x in h2m}
    ref_n_m = {h2m[x] for x in ref_n_h if x in h2m}

    # Map target human symbols to DepMap columns and Entrez IDs
    eff_hdr = pd.read_csv(DM / "CRISPRGeneEffect.csv", nrows=0).columns.tolist()
    sym_to_col = {c.split(" (")[0]: c for c in eff_hdr[1:]}
    target_cols = {sym_to_col[g] for g in GENES if g in sym_to_col}
    hent = {g: parse_entrez(sym_to_col[g]) for g in GENES}
    ment = {g: msym2ent.get(MOUSE_SYMS[g], h2m.get(hent[g])) for g in GENES}

    # 2. DepMap 24Q4 (read only control + target columns for low memory)
    eff = read_selected_csv(DM / "CRISPRGeneEffect.csv", target_cols | ref_e_cols | ref_n_cols)
    dep = read_selected_csv(DM / "CRISPRGeneDependency.csv", target_cols)
    model = pd.read_csv(DM / "Model.csv", index_col=0)
    lin = model.reindex(eff.index)

    # TP53 somatic mutation status (read only TP53 column)
    dam_hdr = pd.read_csv(DM / "OmicsSomaticMutationsMatrixDamaging.csv", nrows=0).columns.tolist()
    hot_hdr = pd.read_csv(DM / "OmicsSomaticMutationsMatrixHotspot.csv", nrows=0).columns.tolist()
    tpd = [c for c in dam_hdr[1:] if c.split(" (")[0] == "TP53"][0]
    tph = [c for c in hot_hdr[1:] if c.split(" (")[0] == "TP53"][0]
    dam = pd.read_csv(DM / "OmicsSomaticMutationsMatrixDamaging.csv", usecols=[dam_hdr[0], tpd], index_col=0)
    hot = pd.read_csv(DM / "OmicsSomaticMutationsMatrixHotspot.csv", usecols=[hot_hdr[0], tph], index_col=0)
    tp53_mut = set(dam.index[dam[tpd] > 0]) | set(hot.index[hot[tph] > 0])
    profiled = set(dam.index) | set(hot.index)

    groups = {
        "all": pd.Series(True, index=eff.index),
        "Bowel": lin["OncotreeLineage"] == "Bowel",
        "Breast": lin["OncotreeLineage"] == "Breast",
        "Kidney": lin["OncotreeLineage"] == "Kidney",
        "Skin_melanoma": (lin["OncotreeLineage"] == "Skin") & lin["OncotreePrimaryDisease"].astype(str).str.contains("Melanoma"),
        "TP53_WT": pd.Series([(i in profiled) and (i not in tp53_mut) for i in eff.index], index=eff.index),
    }

    dm_rows = []
    for g in GENES:
        c = sym_to_col[g]
        for gn, mask in groups.items():
            idx = mask[mask].index
            e = eff.loc[idx, c].dropna()
            d = dep.loc[idx, c].dropna()
            dm_rows.append(dict(
                gene=g, group=gn, n_lines=len(d),
                median_neg_chronos=float((-e).median()),
                frac_neg_chronos_ge_0p5=float(((-e) >= THRESH).mean()),
                n_dep_ge_0p5=int((d >= THRESH).sum()),
                frac_dep_ge_0p5=float((d >= THRESH).mean()),
            ))
    dm_df = pd.DataFrame(dm_rows)
    dm_df.to_csv(RES / "depmap24q4_summary.tsv", sep="\t", index=False, float_format="%.6g")

    # Save per-line DepMap scores for target genes (for plotting/checking)
    per_line_dm = pd.DataFrame({g: -eff[sym_to_col[g]] for g in GENES}, index=eff.index)
    per_line_dm.index.name = "ModelID"
    per_line_dm.sort_index().to_csv(RES / "depmap24q4_neg_chronos.tsv", sep="\t", float_format="%.5g")
    del eff, dep, dam, hot

    # 3. DepMap 26Q1 Chronos (calibrated with Achilles controls)
    e26_hdr = pd.read_csv(DATA / "depmap26q1/gene_effect.csv", nrows=0).columns.tolist()
    sym26 = {c.split(" (")[0]: c for c in e26_hdr[1:]}
    keep26 = {sym26[g] for g in GENES if g in sym26} | (set(e26_hdr[1:]) & (ref_e_cols | ref_n_cols))
    e26 = read_selected_csv(DATA / "depmap26q1/gene_effect.csv", keep26)
    cE26 = [c for c in e26.columns if c in ref_e_cols]
    cN26 = [c for c in e26.columns if c in ref_n_cols]
    mE26 = e26[cE26].median(axis=1)
    mN26 = e26[cN26].median(axis=1)
    r26 = []
    for g in GENES:
        c = sym26[g]
        sc = ((e26[c] - mN26) / (mE26 - mN26)).dropna()
        r26.append(dict(
            gene=g, n_lines=len(sc),
            median_scaled=float(sc.median()),
            n_ge_0p5=int((sc >= THRESH).sum()),
            frac_ge_0p5=float((sc >= THRESH).mean()),
        ))
    pd.DataFrame(r26).to_csv(RES / "depmap26q1_calibrated.tsv", sep="\t", index=False, float_format="%.6g")
    del e26

    # 4. Sanger Project Score (BAGEL Bayes factors, scaled with Achilles controls)
    bf = pd.read_csv(DATA / "sanger/02a_BayesianFactors.tsv", sep="\t", index_col=0)
    alias = {"MRE11": "MRE11A", "FIRRM": "C1orf112", "AARS1": "AARS"}
    ref_e_sg = ref_e_hsym | {alias.get(x, x) for x in ref_e_hsym}
    sg_e = bf.loc[bf.index.isin(ref_e_sg)].median(axis=0)
    sg_n = bf.loc[bf.index.isin(ref_n_hsym)].median(axis=0)
    sg_sc = bf.sub(sg_n, axis=1).div(sg_e - sg_n, axis=1)
    srows = []
    for g in GENES:
        gg = g if g in sg_sc.index else alias.get(g)
        vals = sg_sc.loc[gg].dropna()
        srows.append(dict(
            gene=g, n_lines=len(vals),
            median_scaled=float(vals.median()),
            n_ge_0p5=int((vals >= THRESH).sum()),
            frac_ge_0p5=float((vals >= THRESH).mean()),
        ))
    pd.DataFrame(srows).to_csv(RES / "sanger_summary.tsv", sep="\t", index=False, float_format="%.6g")
    del bf, sg_sc

    # 5. Humagne 2D (Cas12a) construct-level scaled scores (61 screens of 40 cell lines; the screen ID prefix SC-xxxxxx
    #    names the model ACH-xxxxxx). Replicates and time points of one line are collapsed to one score by median.
    hmap = pd.read_csv(DM / "HumagneGuideMap.csv")
    hmap = hmap[hmap["nAlignments"] == 1].drop_duplicates("sgRNA").set_index("sgRNA")
    lfc = pd.read_csv(DM / "HumagneLogfoldChange.csv", index_col=0)
    idx_hm = lfc.index.intersection(hmap.index)
    gene_of = hmap.loc[idx_hm, "Gene"]
    Ec = gene_of[gene_of.isin(ref_e_cols)].index
    Nc = gene_of[gene_of.isin(ref_n_cols)].index
    hm_e = lfc.loc[Ec].median(axis=0)
    hm_n = lfc.loc[Nc].median(axis=0)
    hm_sc = lfc.loc[idx_hm].sub(hm_n, axis=1).div(hm_e - hm_n, axis=1)
    hm_rows = []
    hm_per_screen, hm_per_line = {}, {}
    for g in GENES:
        cons = gene_of[gene_of.str.split(" \\(").str[0] == g].index
        per_scr = hm_sc.loc[cons].median(axis=0).dropna()
        hm_per_screen[g] = per_scr
        per_line = per_scr.groupby(per_scr.index.str.split(".").str[0]).median()
        hm_per_line[g] = per_line
        hm_rows.append(dict(
            gene=g, n_constructs=len(cons), n_screens=len(per_scr), n_lines=len(per_line),
            median_scaled=float(per_line.median()),
            n_ge_0p5=int((per_line >= THRESH).sum()),
            frac_ge_0p5=float((per_line >= THRESH).mean()),
        ))
    pd.DataFrame(hm_rows).to_csv(RES / "humagne2d_summary.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(hm_per_screen).sort_index().to_csv(RES / "humagne2d_per_screen.tsv", sep="\t", float_format="%.5g")
    hm_line_df = pd.DataFrame(hm_per_line).sort_index()
    hm_line_df.index = "ACH-" + hm_line_df.index.str.replace("SC-", "", regex=False)
    hm_line_df.index.name = "ModelID"
    hm_line_df.to_csv(RES / "humagne2d_per_line.tsv", sep="\t", float_format="%.5g")
    del lfc, hm_sc

    # 6. DepMap NextGen 2026 organoid vs 2D tests
    ng = pd.read_csv(DATA / "nextgen/organoids_vs_2d_gene_dependency_tests_full.csv")
    ng["gene"] = ng["Dependency"].astype(str).str.split(" ").str[0]
    ng_sub = ng[ng["gene"].isin(GENES)].copy()
    ng_sub = ng_sub[["gene", "OrganoidsMean", "OrganoidsN", "AdherentMean", "AdherentN",
                     "MeanDifference", "MannWhitneyPValue", "MannWhitneyFDR", "DropEssential"]]
    ng_sub.sort_values("gene").to_csv(RES / "nextgen_organoids_vs_2d.tsv", sep="\t", index=False, float_format="%.6g")

    # 7. Mouse ORCS screens (Lawson mTKO + independent libraries)
    m_rows, m_qc = [], []
    lawson_last_full = {}
    lawson_all_full = {}
    for sid in sorted(MOUSE_SCREENS):
        line, panel, col, is_last, tr = MOUSE_SCREENS[sid]
        raw, sym, ali = read_orcs_screen("mus_musculus", sid, col, tr)
        sc, nE, nN, mE, mN = scale_series(raw, ref_e_m, ref_n_m)
        m_qc.append(dict(
            screen=sid, line=line, panel=panel, is_last=is_last, n_genes=len(sc),
            n_ref_e=nE, n_ref_n=nN,
            ref_e_frac_ge_0p5=float((sc[sc.index.isin(ref_e_m)] >= THRESH).mean()),
            ref_n_frac_ge_0p5=float((sc[sc.index.isin(ref_n_m)] >= THRESH).mean()),
        ))
        rec = dict(screen=sid, line=line, panel=panel, is_last=is_last)
        for g in GENES:
            mg = MOUSE_SYMS[g]
            e = ment.get(g)
            val = float(sc.get(e, np.nan)) if e is not None else np.nan
            if np.isnan(val):
                hits = sym[sym == mg].index.tolist() or ali[ali.str.split("|").apply(lambda L: mg in L)].index.tolist()
                if hits:
                    val = float(sc.get(hits[0], np.nan))
            rec[g] = val
        m_rows.append(rec)
        if panel == "Lawson_mTKO":
            hs = sc[sc.index.isin(m2h)].copy()
            hs.index = [m2h[i] for i in hs.index]
            hs = hs[~hs.index.duplicated()]
            lawson_all_full[sid] = hs
            if is_last:
                lawson_last_full[line] = hs

    m_df = pd.DataFrame(m_rows)
    m_df.to_csv(RES / "mouse_scaled_scores.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(m_qc).to_csv(RES / "mouse_screen_qc.tsv", sep="\t", index=False, float_format="%.6g")

    # Collapse independent mouse screens to one score per cell line (mean across replicates/screens in same study)
    indep_rows = []
    for (panel, line), grp in m_df[m_df["panel"] != "Lawson_mTKO"].groupby(["panel", "line"], sort=True):
        rec = dict(panel=panel, line=line, n_screens=len(grp))
        for g in GENES:
            rec[g] = float(grp[g].mean())
        indep_rows.append(rec)
    pd.DataFrame(indep_rows).to_csv(RES / "mouse_independent_lines.tsv", sep="\t", index=False, float_format="%.6g")

    # 8. Human TKO / BAGEL screens (28 screens -> 24 unique cell lines)
    h_rows, h_qc = [], []
    h_full = {}
    for sid in sorted(HUMAN_TKO):
        line, grp = HUMAN_TKO[sid]
        raw, sym, ali = read_orcs_screen("homo_sapiens", sid, "SCORE.1", None)
        sc, nE, nN, mE, mN = scale_series(raw, ref_e_h, ref_n_h)
        h_qc.append(dict(
            screen=sid, line=line, group=grp, n_genes=len(sc),
            n_ref_e=nE, n_ref_n=nN,
            ref_e_frac_ge_0p5=float((sc[sc.index.isin(ref_e_h)] >= THRESH).mean()),
            ref_n_frac_ge_0p5=float((sc[sc.index.isin(ref_n_h)] >= THRESH).mean()),
        ))
        rec = dict(screen=sid, line=line, group=grp)
        for g in GENES:
            val = float(sc.get(hent[g], np.nan))
            if np.isnan(val):
                alt = alias.get(g)
                hits = sym[sym.isin([g] + ([alt] if alt else []))].index.tolist()
                if hits:
                    val = float(sc.get(hits[0], np.nan))
            rec[g] = val
        h_rows.append(rec)
        h_full[sid] = sc

    h_df = pd.DataFrame(h_rows)
    h_df.to_csv(RES / "human_tko_screens.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(h_qc).to_csv(RES / "human_tko_qc.tsv", sep="\t", index=False, float_format="%.6g")

    # Collapse human TKO screens to 24 unique lines by median (the five HEK293-derived screens form one line)
    line_group = {line: grp for line, grp in HUMAN_TKO.values()}
    h_lines = h_df.groupby("line", sort=True)[GENES].median()
    h_lines.insert(0, "group", [line_group[ln] for ln in h_lines.index])
    h_lines.reset_index().to_csv(RES / "human_tko_lines.tsv", sep="\t", index=False, float_format="%.6g")

    # 9. Platform-matched TKO/BAGEL comparison (mouse 6 last time point vs human 24 unique lines)
    law_last = m_df[(m_df["panel"] == "Lawson_mTKO") & (m_df["is_last"])].set_index("line").sort_index()
    law_mean2 = m_df[m_df["panel"] == "Lawson_mTKO"].groupby("line", sort=True)[GENES].mean()
    law_last[["screen"] + GENES].reset_index().to_csv(RES / "mouse_lawson_last.tsv", sep="\t", index=False, float_format="%.6g")
    law_mean2.reset_index().to_csv(RES / "mouse_lawson_mean2tp.tsv", sep="\t", index=False, float_format="%.6g")

    tko_rows = []
    subsets = [
        ("all_24", h_lines.index.tolist()),
        ("carcinoma_sarcoma_10", h_lines.index[h_lines["group"] == "carcinoma_sarcoma"].tolist()),
        ("GBM_NS_12", h_lines.index[h_lines["group"] == "GBM_NS"].tolist()),
        ("noncancer_2", h_lines.index[h_lines["group"] == "noncancer"].tolist()),
    ]
    for g in GENES:
        mv = law_last[g].dropna()
        mv2 = law_mean2[g].dropna()
        a = int((mv >= THRESH).sum())
        a2 = int((mv2 >= THRESH).sum())
        for sname, lines in subsets:
            hv = h_lines.loc[lines, g].dropna()
            b = int((hv >= THRESH).sum())
            _, p = fisher_exact([[a, len(mv) - a], [b, len(hv) - b]])
            _, p2 = fisher_exact([[a2, len(mv2) - a2], [b, len(hv) - b]])
            tko_rows.append(dict(
                gene=g, human_set=sname,
                mouse_n=len(mv), mouse_median=float(mv.median()),
                mouse_min=float(mv.min()), mouse_max=float(mv.max()),
                mouse_n_ge_0p5=a,
                mouse_mean2_median=float(mv2.median()), mouse_mean2_n_ge_0p5=a2,
                human_n=len(hv), human_median=float(hv.median()),
                human_n_ge_0p5=b,
                fisher_p=float(p), fisher_p_mean2=float(p2),
            ))
    pd.DataFrame(tko_rows).to_csv(RES / "tko_mouse_vs_human.tsv", sep="\t", index=False, float_format="%.6g")

    # 10. Genome-wide TKO/BAGEL mouse vs human medians across all 1:1 orthologs
    law_mat = pd.DataFrame(lawson_last_full)
    # Collapse human TKO full screens to 24 unique lines
    line_to_sids = {}
    for sid, (ln, _) in HUMAN_TKO.items():
        line_to_sids.setdefault(ln, []).append(sid)
    h_line_mat = pd.DataFrame({
        ln: pd.DataFrame({sid: h_full[sid] for sid in sorted(sids)}).median(axis=1)
        for ln, sids in sorted(line_to_sids.items())
    })
    m_med = law_mat.dropna().median(axis=1)
    h_med = h_line_mat.dropna(thresh=int(np.ceil(0.8 * h_line_mat.shape[1]))).median(axis=1)
    common_ent = sorted(set(m_med.index) & set(h_med.index))
    gw = pd.DataFrame({
        "entrez": common_ent,
        "symbol": [h2sym.get(e, str(e)) for e in common_ent],
        "mouse_median": [float(m_med[e]) for e in common_ent],
        "human_median": [float(h_med[e]) for e in common_ent],
        "mouse_n_ge_0p5": [int((law_mat.loc[e] >= THRESH).sum()) for e in common_ent],
        "human_n_ge_0p5": [int((h_line_mat.loc[e].dropna() >= THRESH).sum()) for e in common_ent],
        "human_n": [int(h_line_mat.loc[e].notna().sum()) for e in common_ent],
    })
    gw["gap_mouse_minus_human"] = gw["mouse_median"] - gw["human_median"]
    gw = gw.sort_values(["gap_mouse_minus_human", "symbol"], ascending=[False, True]).reset_index(drop=True)
    gw["rank_mouse_over_human"] = np.arange(1, len(gw) + 1)
    gw.to_csv(RES / "tko_genomewide_medians.tsv", sep="\t", index=False, float_format="%.6g")

    pd.DataFrame([dict(n_one_to_one_pairs=len(orth), n_tko_genomewide_overlap=len(gw))]).to_csv(
        RES / "orthology_summary.tsv", sep="\t", index=False)
    print(f"MGI 1:1 orthologs: {len(orth)}; genome-wide TKO overlap: {len(gw)}")
    print(gw[gw["symbol"].isin(GENES)][["symbol", "mouse_median", "human_median", "gap_mouse_minus_human", "rank_mouse_over_human", "mouse_n_ge_0p5", "human_n_ge_0p5"]].to_string(index=False))
    print("done")


if __name__ == "__main__":
    main()
