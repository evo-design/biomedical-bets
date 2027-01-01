"""Collect every number the page shows into numbers.json. Reads results/ only."""
import json
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis/pigc-gpi-proteins"
RES = A / "results"
SHOW = ["CD58", "ACHE", "EFNA1", "BST2", "CNTN3", "NCAM1", "CD14", "RGMA", "RTN4R", "CTSE", "KEL", "PSCA", "XPNPEP2",
        "LYPD8"]


def tsv(name):
    return pd.read_csv(RES / name, sep="\t")


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if np.isnan(x) else float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def main():
    N = {}
    panel = tsv("olink_panel.tsv")
    ps = tsv("plasma_scan.tsv")
    N["read_set"] = dict(n=len(ps), gpi=int(ps.gpi_any.sum()), background=int(ps.background.sum()))
    N["panel"] = dict(proteins=len(panel), gpi_lipidation=int(panel.gpi.sum()), gpi_any=int(panel.gpi_any.sum()))
    if ps.n_file.nunique() != 1:
        raise SystemExit(f"Olink files disagree on n: {sorted(ps.n_file.unique())}")
    N["n"] = int(ps.n_file.iloc[0])
    N["allele_freq_A"] = float(ps[ps.protein == "CD14"].af_A.iloc[0])
    N["proteins"] = {p: dict(z=float(r.z), beta=float(r.beta), se=float(r.se), p=float(r.p), gpi_any=bool(r.gpi_any))
                     for p in SHOW for _, r in ps[ps.protein == p].iterrows()}
    if set(N["proteins"]) != set(SHOW):
        raise SystemExit(f"missing proteins: {set(SHOW) - set(N['proteins'])}")
    # GPI-anchored proteins with a fine-mapped or GWAS Catalog signal near PIGC
    named_gpi = ["ACHE", "BST2", "CD14", "CNTN3", "EFNA1", "NCAM1", "RGMA", "RTN4R"]
    N["named_gpi_direction"] = dict(n=len(named_gpi), raised=sum(N["proteins"][p]["z"] > 0 for p in named_gpi),
                                    lowered=sum(N["proteins"][p]["z"] < 0 for p in named_gpi))
    t = tsv("targets.tsv")
    fm = t[t.fine_mapped]
    N["targets"] = sorted(fm.protein)
    N["targets_ot"] = {r.protein: dict(pip=float(r.pip_rs1063412), top_log10p=float(r.top_log10p), lead=r.leadVariantId)
                       for _, r in fm.iterrows()}
    N["targets_raised"] = sorted(fm[fm.z > 0].protein)
    N["targets_lowered"] = sorted(fm[fm.z < 0].protein)
    N["tests"] = {r.test: {k: r[k] for k in ["n1", "n2", "median1", "median2", "p"]} for _, r in tsv("tests.tsv").iterrows()}
    held = tsv("heldout_gpi.tsv")
    h05 = held[held.p_z < 0.05]
    N["heldout_p05_sign"] = dict(n=len(h05), raised=int((h05.z > 0).sum()), lowered=int((h05.z < 0).sum()))
    N["heldout_bonf_proteins"] = sorted(held[held.bonferroni].protein)
    N["heldout_bonf_file_proteins"] = sorted(held[held.bonferroni_file].protein)

    cl = tsv("ot_clpp.tsv")
    w = cl.pivot_table(index="protein", columns="qtl_gene", values="max_clpp")
    N["clpp"] = {p: {g: float(w.loc[p, g]) for g in ["PIGC", "C1orf105", "SUCO"]} for p in w.index}
    N["clpp_pigc_highest"] = int((w.PIGC > w.drop(columns="PIGC").max(axis=1)).sum())
    N["clpp_pigc_range"] = [float(w.PIGC.min()), float(w.PIGC.max())]
    N["clpp_c1orf105_range"] = [float(w.C1orf105.min()), float(w.C1orf105.max())]
    ns = cl.pivot_table(index="protein", columns="qtl_gene", values="n_qtl_sets_shared")
    N["clpp_sets_shared"] = {g: [int(ns[g].min()), int(ns[g].max())] for g in ["PIGC", "C1orf105", "SUCO"]}
    N["clpp_best_set"] = {f"{r.protein} {r.qtl_gene}": r.best_qtl_study for r in cl.itertuples()
                          if r.qtl_gene in ("PIGC", "C1orf105", "SUCO")}

    q = tsv("ot_qtl_rs1063412.tsv")
    ex = q[(q.gene == "PIGC") & (q.studyType == "eqtl")].copy()   # eQTL Catalogue expression sets at all levels
    N["pigc_eqtl"] = dict(sets=len(ex), lowered=int((ex.beta_rs1063412_A < 0).sum()), projects=int(ex.projectId.nunique()),
                          beta_min=float(ex.beta_rs1063412_A.min()), beta_max=float(ex.beta_rs1063412_A.max()),
                          pip_max=float(ex.pip_rs1063412.max()))
    ex["level"] = ex.studyId.str.extract(r"_(ge|exon|tx)_", expand=False)
    if ex.level.isna().any():
        raise SystemExit(f"PIGC expression sets of unknown level: {list(ex[ex.level.isna()].studyId)}")
    N["pigc_eqtl_level"] = {lv: dict(sets=len(g), lowered=int((g.beta_rs1063412_A < 0).sum()),
                                     projects=int(g.projectId.nunique()), beta_min=float(g.beta_rs1063412_A.min()),
                                     beta_max=float(g.beta_rs1063412_A.max()))
                            for lv, g in ex.groupby("level")}
    tx = ex[ex.level == "tx"].studyId.str.extract(r"_(enst\d+)$", expand=False).str.upper()
    N["pigc_eqtl_tx_transcripts"] = sorted(tx.unique())
    # transcript-usage (txrevise) sets: event and transcript, with the sign of rs1063412-A
    tu = q[(q.gene == "PIGC") & (q.studyType == "tuqtl")].copy()
    ev = tu.studyId.str.extract(r"_grp_\d+_(upstream|downstream)_(enst\d+)$")
    tu["event"] = ev[0] + " " + ev[1].str.upper()
    N["pigc_tuqtl"] = {e: dict(sets=len(g), raised=int((g.beta_rs1063412_A > 0).sum()),
                               lowered=int((g.beta_rs1063412_A < 0).sum())) for e, g in tu.groupby("event")}
    N["c1orf105_eqtl_sets"] = sorted(q[(q.gene == "C1orf105") & (q.studyType == "eqtl")].studyId)
    N["qtl_counts"] = {f"{g} {s}": int(n) for (g, s), n in q.groupby(["gene", "studyType"]).size().items()}
    eq = tsv("eqtl_rs1063412.tsv")
    N["eqtlgen"] = {r.GeneSymbol: dict(z_A=float(r.z_A), p=float(r.Pvalue), n=int(r.NrSamples)) for _, r in eq.iterrows()}

    a2 = tsv("a2d_rows.tsv")
    N["a2d"] = {r.accession: dict(protein=r.protein, study=r.study, n=int(r.n), beta=float(r.beta), se=float(r.se),
                                  z=float(r.z), p=float(r.p), af_A=float(r.af_A),
                                  ci=[float(r.beta - 1.959964 * r.se), float(r.beta + 1.959964 * r.se)])
                for _, r in a2.iterrows()}
    r = tsv("ages_rs2269615.tsv").iloc[0]   # rs2269615, the INTERVAL lead
    N["ages_rs2269615"] = dict(allele=r.allele, beta=float(r.beta), af=float(r.af))
    ca = tsv("catalog_a2d.tsv")
    N["catalog_a2d"] = [{k: r[k] for k in ["protein", "FIRST AUTHOR", "PUBMEDID", "STUDY ACCESSION", "INITIAL SAMPLE SIZE",
                                           "lead_rsid", "distance_bp", "P-VALUE", "OR or BETA", "95% CI (TEXT)",
                                           "r2_rs1063412_GBR"]} for _, r in ca.iterrows()]
    y = ca[ca["FIRST AUTHOR"] == "Yang C"]
    if len(y) != 1:
        raise SystemExit("expected one Yang et al. alpha2delta-3 row")
    N["yang_distance_kb"] = round(abs(int(y.distance_bp.iloc[0])) / 1000, 1)
    g = tsv("ot_genes.tsv").set_index("approvedSymbol")
    N["genes"] = {k: dict(start=int(g.loc[k, "start"]), end=int(g.loc[k, "end"]), strand=int(g.loc[k, "strand"]))
                  for k in ["PIGC", "C1orf105", "SUCO"]}
    cd = tsv("catalog_cd14.tsv")
    N["catalog_cd14"] = [{k: r[k] for k in ["FIRST AUTHOR", "STUDY ACCESSION", "INITIAL SAMPLE SIZE", "lead_rsid",
                                            "P-VALUE", "OR or BETA", "r2_rs1063412_GBR"]} for _, r in cd.iterrows()]
    N["ld_gbr"] = {r.variant: dict(r2=float(r.r2), d_prime=float(r.d_prime)) for r in tsv("ld_gbr.tsv").itertuples()}
    x = tsv("vep_rs1063412.tsv").iloc[0]
    N["vep"] = dict(amino_acids=x.amino_acids, protein_start=int(x.protein_start), sift=x.sift,
                    sift_score=float(x.sift_score), polyphen=x.polyphen, polyphen_score=float(x.polyphen_score))
    out = A / "numbers.json"
    out.write_text(json.dumps(clean(N), indent=1) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
