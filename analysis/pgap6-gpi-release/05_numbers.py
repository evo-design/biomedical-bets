"""Collect every number shown on the PGAP6 page into numbers.json (values as computed; the page rounds them).

Reads results/ (00-04) and the Ensembl LD and VEP files in dl/ensembl."""
import json
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pgap6-gpi-release"
RES = A / "results"
ENS = DATA / "pgap6-gpi-release/dl/ensembl"
SHOW = ["CNTN1", "CNTN3", "LYPD3", "PRSS8", "NCAM2", "CFC1", "ART3", "EFNA4", "UMOD", "EFNA1", "TCTN3", "TDGF1",
        "NCAM1", "CNTN4", "GFRA1", "CD55", "CEACAM6", "KIRREL2", "CD6", "PDIA2", "LY6D"]
PGAP6_TX, MRPL28_TX = "ENST00000431232", "ENST00000199706"


def tsv(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


def ld(a, b, pop):
    d = json.load(open(ENS / f"ld_{a}_{b}_{pop}.json"))
    if not d:
        return None
    return dict(r2=float(d[0]["r2"]), d_prime=float(d[0]["d_prime"]))


def vep(name, tx):
    d = json.load(open(ENS / name))
    for r in d:
        for t in r.get("transcript_consequences", []):
            if t.get("transcript_id") == tx:
                return {k: t.get(k) for k in ["gene_symbol", "consequence_terms", "amino_acids", "protein_start",
                                              "sift_prediction", "sift_score", "polyphen_prediction",
                                              "polyphen_score"]}
    raise SystemExit(f"{tx} not in {name}")


def clpp_matched():
    """PGAP6 has several times more molecular-QTL credible sets than MRPL28, so the best CLPP is taken over more sets.
    Repeat the CLPP comparison of 02_opentargets.py within the QTL datasets (one study, tissue or cell type, condition,
    and quantification method) that hold credible sets for both genes, and report the per-set counts of overlapping
    QTL sets for each gene."""
    cs = tsv("ot_window_sets.tsv")
    v = tsv("ot_window_variants.tsv.gz")
    kp = tsv("ot_pqtl_sets.tsv")
    q = cs[cs.studyType.isin(["eqtl", "sqtl", "tuqtl", "sceqtl", "scsqtl", "sctuqtl"]) &
           cs.gene.isin(["PGAP6", "MRPL28"])].copy()
    # eQTL Catalogue ids start with the study and dataset (qtsNNN_qtdNNN); FinnGen single-cell ids end in the gene id
    q["dataset"] = q.studyId.str.extract(r"^(qts\d+_qtd\d+)")[0].fillna(
        q.studyId.str.extract(r"^(.*?)_ensg\d+$", flags=re.IGNORECASE)[0])
    if q.dataset.isna().any():
        raise SystemExit(f"QTL study ids without a dataset key: {q[q.dataset.isna()].studyId.head().tolist()}")
    both = set(q[q.gene == "PGAP6"].dataset) & set(q[q.gene == "MRPL28"].dataset)
    vq = v[v.credibleSetId.isin(set(q.id))][["credibleSetId", "variantId", "posteriorProbability"]]
    rows = []
    for _, s in kp[kp.signal != "other"].iterrows():
        vp = v[v.credibleSetId == s.credibleSetId][["variantId", "posteriorProbability"]]
        mm = vp.merge(vq, on="variantId", suffixes=("_p", "_q"))
        mm["pp"] = mm.posteriorProbability_p * mm.posteriorProbability_q
        cl = mm.groupby("credibleSetId").pp.sum().rename("clpp").reset_index().merge(
            q[["id", "gene", "dataset"]], left_on="credibleSetId", right_on="id")
        r = dict(protein=s.protein, signal=s.signal)
        for g in ["PGAP6", "MRPL28"]:
            sub = cl[cl.gene == g]
            m = sub[sub.dataset.isin(both)]
            r[f"{g}_sets"] = int((sub.clpp > 0).sum())
            r[f"{g}_max"] = float(sub.clpp.max()) if len(sub) else 0.0
            r[f"{g}_max_matched"] = float(m.clpp.max()) if len(m) else 0.0
        rows.append(r)
    d = pd.DataFrame(rows)
    full = pd.read_csv(RES / "ot_clpp.tsv", sep="\t").pivot_table(index=["protein", "signal"], columns="qtl_gene",
                                                                    values="max_clpp")
    chk = d.set_index(["protein", "signal"])
    if not (np.allclose(chk.PGAP6_max, full.PGAP6.reindex(chk.index)) and
            np.allclose(chk.MRPL28_max, full.MRPL28.reindex(chk.index))):
        raise SystemExit("recomputed CLPP does not match ot_clpp.tsv")
    c = d[d.signal == "common"]
    ratio = c.PGAP6_sets / c.MRPL28_sets
    return dict(datasets_pgap6=int(q[q.gene == "PGAP6"].dataset.nunique()),
                datasets_mrpl28=int(q[q.gene == "MRPL28"].dataset.nunique()), datasets_both=len(both),
                common_set_ratio_min=float(ratio.min()), common_set_ratio_max=float(ratio.max()),
                sets=len(d), pgap6_higher_matched=int((d.PGAP6_max_matched > d.MRPL28_max_matched).sum()),
                per_set=d.to_dict("records"))


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [clean(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def main():
    N = {}
    ps = tsv("plasma_scan.tsv")
    N["read_set"] = dict(n=len(ps), gpi=int(ps.gpi_any.sum()), background=int(ps.background.astype(bool).sum()),
                         lee_graded=int((ps.lee_class.fillna("") != "").sum()))
    panel = tsv("olink_panel.tsv")
    N["panel"] = dict(proteins=len(panel), gpi_lipidation=int(panel.gpi.sum()), gpi_any=int(panel.gpi_any.sum()))
    first = ps.iloc[0]
    N["allele_freq"] = {v: float(first[f"af_{v}"]) for v in ["rs2071916", "rs3743887", "rs28365941", "rs3830160"]}
    N["n"] = int(first.n)
    prot = {}
    for p in SHOW:
        r = ps[ps.protein == p]
        if len(r) != 1:
            raise SystemExit(f"{p} not in the read set")
        r = r.iloc[0]
        prot[p] = {f"{k}_{v}": r[f"{k}_{v}"] for v in ["rs2071916", "rs3743887", "rs28365941", "rs3830160"]
                   for k in ["z", "beta", "p"]}
        prot[p]["gpi_any"] = bool(r.gpi_any)
        prot[p]["lee_class"] = r.lee_class if isinstance(r.lee_class, str) else ""
    N["proteins"] = prot
    N["gws_rs2071916"] = sorted(ps[ps.p_rs2071916 < 5e-8].protein.tolist())
    N["gws_rs2071916_gpi"] = sorted(ps[(ps.p_rs2071916 < 5e-8) & ps.gpi_any].protein.tolist())

    t = tsv("tests.tsv").set_index("test")
    N["tests"] = {k: t.loc[k].drop("note").to_dict() for k in t.index}
    held = tsv("heldout_gpi.tsv")
    N["heldout_bonferroni_proteins"] = held[held.p_rs2071916 < 0.05 / N["panel"]["proteins"]][
        ["protein", "z_rs2071916"]].to_dict("records")
    lee = tsv("lee_classes.tsv")
    N["lee_counts"] = lee.lee_class.value_counts().to_dict()
    N["lee_table_rows"] = len(tsv("lee2020_table1.tsv"))

    ot = tsv("ot_pqtl_sets.tsv")
    sig = ot[ot.signal.isin(["common", "R567W"])]
    N["ukbppp_sets"] = sig[["protein", "signal", "lead", "top_log10p", "pip_rs2071916", "pip_I310V_rs2071915",
                            "pip_R567W_rs3743887", "log10p_R567W_rs3743887", "beta_R567W_rs3743887", "pip_rs3830160",
                            "n_variants"]].to_dict("records")
    N["ukbppp_common_proteins"] = sorted(sig[sig.signal == "common"].protein.unique().tolist())
    N["ukbppp_r567w_proteins"] = sorted(sig[sig.signal == "R567W"].protein.unique().tolist())
    N["ukbppp_rs3830160_outside"] = sorted(sig[(sig.signal == "common") & (sig.pip_rs3830160 == 0)].protein.tolist())
    clpp = tsv("ot_clpp.tsv")
    N["clpp"] = clpp[["protein", "signal", "qtl_gene", "max_clpp", "best_qtl_type", "best_qtl_study"]].to_dict("records")
    wide = clpp.pivot_table(index=["protein", "signal"], columns="qtl_gene", values="max_clpp").reset_index()
    if len(wide) != 12:
        raise SystemExit(f"expected 12 pQTL sets with CLPP, got {len(wide)}")
    N["clpp_pgap6_higher"] = {"sets": len(wide), "pgap6_higher": int((wide.PGAP6 > wide.MRPL28).sum()),
                              "mrpl28_higher": wide[wide.MRPL28 >= wide.PGAP6][["protein", "signal"]].to_dict("records")}
    N["clpp_matched"] = clpp_matched()
    q = tsv("ot_pgap6_qtl.tsv")
    best = q.sort_values("pip", ascending=False).groupby(["gene", "variant"]).head(1)
    N["qtl_best"] = best[["gene", "variant", "qtl_type", "studyId", "project", "pip", "beta", "log10p"]].to_dict(
        "records")
    N["qtl_counts"] = {f"{g} {v}": int(n) for (g, v), n in q.groupby(["gene", "variant"]).size().items()}

    rep = tsv("catalog_replication.tsv")
    N["replication"] = rep.to_dict("records")
    N["replication_p"] = {f"{r['protein']} {r['FIRST AUTHOR']}": float(r["P-VALUE"]) for _, r in rep.iterrows()}

    # R567W-A lies on the rs2071916-C background (D' 1.0), so linkage alone gives it r times the common z, with r from
    # the UK Biobank allele frequencies: r^2 = pA (1 - pC) / ((1 - pA) pC)
    pa_, pc_ = N["allele_freq"]["rs3743887"], N["allele_freq"]["rs2071916"]
    r = float(np.sqrt(pa_ * (1 - pc_) / ((1 - pa_) * pc_)))
    N["r567w_linkage"] = dict(r=r, r2=r * r, expected_z={p: r * prot[p]["z_rs2071916"] for p in
                                                          ["CNTN1", "CNTN3", "LYPD3", "PRSS8", "NCAM2"]})
    N["ld"] = {f"rs2071916-{b} {pop}": ld("rs2071916", b, pop) for pop in ["GBR", "YRI"]
               for b in ["rs2071915", "rs3743887", "rs3830160", "rs763146", "rs11641693", "rs61261356"]}
    N["ld"].update({f"rs3830160-rs11641693 {pop}": ld("rs3830160", "rs11641693", pop) for pop in ["GBR", "YRI"]})
    N["vep"] = {"I310V": vep("vep_16_376432_C.json", PGAP6_TX), "R567W": vep("vep_16_374277_A.json", PGAP6_TX),
                "rs3830160": vep("vep_16_369092_G.json", MRPL28_TX)}
    json.dump(clean(N), open(A / "numbers.json", "w"), indent=1)
    print(json.dumps(clean({k: N[k] for k in ["read_set", "panel", "allele_freq", "ukbppp_common_proteins",
                                              "ukbppp_r567w_proteins", "ukbppp_rs3830160_outside", "vep"]}),
                     indent=1))


if __name__ == "__main__":
    main()
