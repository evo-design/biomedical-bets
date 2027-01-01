"""Step 8: collect every number shown on the page into numbers.json (reads results/ and eqtl_datasets.tsv)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402

N = {}

# ---------------------------------------------------------------- Open Targets colocalizations with aneurysm GWAS
co = pd.read_csv(RES / "ot_spp1_coloc_aneurysm.tsv", sep="\t")
co["qtl_type"] = co["qtl_studyType_x"]
hi = co[co.h4 >= 0.8]
ot = {"n_rows": int(len(co)), "n_rows_h4_08": int(len(hi)), "methods": sorted(co.colocalisationMethod.unique())}
per = {}
for gid, s in hi.groupby("gwas_studyId"):
    d = {"trait": s.gwas_traitFromSource.iloc[0], "cases": int(s.gwas_nCases.iloc[0]),
         "controls": int(s.gwas_nControls.iloc[0]), "pubmed": str(int(s.gwas_pubmedId.iloc[0]))}
    for qt, x in s.groupby("qtl_type"):
        d[qt] = {"n": int(len(x)), "raise_lowers_risk": int((x.betaRatioSignAverage < 0).sum()),
                 "raise_raises_risk": int((x.betaRatioSignAverage > 0).sum()),
                 "unsigned": int(x.betaRatioSignAverage.isna().sum())}
    per[gid] = d
ot["per_gwas"] = per
mvp = hi[hi.gwas_studyId.isin(["GCST90475992", "GCST90475993", "GCST90475994"]) & (hi.qtl_type == "eqtl")]
e1 = mvp[mvp.gwas_studyId == "GCST90475994"]
quant = e1.qtl_studyId.str.extract(r"_(ge|exon|tx|txrev|microarray|leafcutter)_")[0]
ot["mvp_eqtl"] = {
    "n_sets": int(e1.qtl_studyId.nunique()), "n_pairs_3_phecodes": int(len(mvp)),
    "pairs_raise_lowers_risk": int((mvp.betaRatioSignAverage < 0).sum()),
    "pairs_raise_raises_risk": int((mvp.betaRatioSignAverage > 0).sum()),
    "pairs_unsigned": int(mvp.betaRatioSignAverage.isna().sum()),
    "n_projects": int(e1.qtl_projectId.nunique()), "projects": e1.qtl_projectId.value_counts().to_dict(),
    "quant": quant.value_counts().to_dict(),
    "h4_min": float(mvp.h4.min()), "h4_max": float(mvp.h4.max()),
    "n_gene_level": int(quant.isin(["ge", "microarray"]).sum()),
    # exon- and transcript-level signals are re-quantifications of the same datasets
    "n_exon_tx_level": int(quant.isin(["exon", "tx"]).sum()),
    "n_gtex_tissues": int(e1[e1.qtl_projectId == "GTEx_v10"].qtl_biosampleFromSourceId.nunique()),
    "n_pairs_broader_codes": int(len(mvp[mvp.gwas_studyId != "GCST90475994"])),
    "n_macrophage": int((e1.qtl_biosampleFromSourceId == "CL_0000235").sum()),
    "n_monocyte": int((e1.qtl_biosampleFromSourceId == "CL_0002057").sum()),
    "n_gtex": int((e1.qtl_projectId == "GTEx_v10").sum()),
    "n_other_cells_tissues": int((~e1.qtl_biosampleFromSourceId.isin(["CL_0000235", "CL_0002057"])).sum()),
}
pq = hi[hi.qtl_type == "pqtl"]
ot["pqtl"] = {"studies": sorted(pq.qtl_studyId.unique()), "n_mvp_codes_raise_lowers_risk":
              int((pq[pq.gwas_studyId != "GCST90432152"].betaRatioSignAverage < 0).sum())}
ot["aaagen_unsigned_rows"] = int(co[co.gwas_studyId == "GCST90432152"].betaRatioSignAverage.isna().sum())
nbr = pd.read_csv(RES / "ot_neighbor_genes.tsv", sep="\t")
ot["neighbor_genes"] = {r.gene: {"n_qtl_studies": int(r.n_qtl_studies), "n_qtl_credible_sets": int(r.n_qtl_credible_sets),
                                 "n_coloc_rows_aneurysm": int(r.n_coloc_rows_aneurysm)} for r in nbr.itertuples()}
ot["neighbor_genes_coloc_rows"] = int(nbr.n_coloc_rows_aneurysm.sum())
N["ot"] = ot

# ---------------------------------------------------------------- eQTL Catalogue effects of the G allele
L = pd.read_csv(RES / "eqtl_rs1471401.tsv", sep="\t")
s = L[L.gene == "SPP1"]
sig = s[s.p < 1e-4]
exc = sig[sig.beta_G > 0]
art = s[s.group.str.startswith("artery_")].set_index("group")
st = pd.read_csv(HERE / "eqtl_datasets.tsv", sep="\t")   # every bulk gene-level release 8 dataset and its status
N["eqtl"] = {
    "n_datasets_selected": int(len(st)), "n_datasets_read": int((st.status == "read").sum()),
    "n_datasets_unavailable": int((st.status == "unavailable").sum()),
    "n_datasets_with_gene_rows": int(((st.status == "read") & (st.n_rows > 0)).sum()),
    "n_datasets_read_no_gene_rows": int(((st.status == "read") & (st.n_rows == 0)).sum()),
    "unavailable_by_study": st[st.status == "unavailable"].study_label.value_counts().to_dict(),
    "n_traits": int(len(s)), "n_datasets": int(s.dataset_id.nunique()),
    "n_datasets_window": int(pd.read_csv(RES / "coloc_finngen_aaa.tsv", sep="\t").dataset_id.nunique()),
    "n_sig": int(len(sig)), "n_sig_G_lowers": int((sig.beta_G < 0).sum()),
    "exception": {"study": exc.study.iloc[0], "group": exc.group.iloc[0], "beta_G": float(exc.beta_G.iloc[0]),
                  "p": float(exc.p.iloc[0])} if len(exc) == 1 else None,
    "exceptions": [{"study": r.study, "group": r.group, "beta_G": float(r.beta_G), "p": float(r.p)}
                   for r in exc.itertuples()],
    "artery": {g: {"beta_G": float(art.loc[g, "beta_G"]), "se": float(art.loc[g, "se"]), "p": float(art.loc[g, "p"]),
                   "n": int(art.loc[g, "n"])} for g in art.index},
    "strongest": {"study": sig.study.iloc[0], "group": sig.group.iloc[0], "beta_G": float(sig.beta_G.iloc[0]),
                  "p": float(sig.p.iloc[0])},
    "n_sig_studies": int(sig.study.nunique()),
    "gtex_blood": {k: float(s[(s.study == "GTEx_v10") & (s.group == "blood")][k].iloc[0]) for k in ["beta_G", "p"]},
    # neighboring genes: traits with p below 1e-4 and how many have lower expression with each G allele
    "other_genes_sig": {g: {"n_traits": int((L.gene == g).sum()), "n_sig": int(((L.gene == g) & (L.p < 1e-4)).sum()),
                            "n_sig_G_lowers": int(((L.gene == g) & (L.p < 1e-4) & (L.beta_G < 0)).sum())}
                        for g in ["MEPE", "IBSP", "DMP1"]},
}

# ---------------------------------------------------------------- colocalization with FinnGen
C = pd.read_csv(RES / "coloc_finngen_aaa.tsv", sep="\t")
cs = C[C.gene == "SPP1"]
top = cs.iloc[0]
N["coloc"] = {
    "n_tested": int(len(cs)), "max_pp4": float(top.PP4), "pp3_at_max": float(top.PP3),
    "max_study": top.study, "max_group": top.group, "max_top_snp": top.top_snp,
    "n_pp4_05": int((cs.PP4 >= 0.5).sum()), "n_pp4_05_concordant": int(((cs.PP4 >= 0.5) & (cs.direction < 0)).sum()),
    "n_pp4_08": int((cs.PP4 >= 0.8).sum()),
    "tibial_artery_pp4": float(cs[cs.group == "artery_tibial"].PP4.max()),
    "other_genes_max_pp4": {g: float(C[C.gene == g].PP4.max()) for g in ["MEPE", "IBSP", "DMP1"]},
    "other_genes": {g: {"n_tested": int(len(x)), "n_pp4_05": int((x.PP4 >= 0.5).sum()),
                        "n_pp4_05_concordant": int(((x.PP4 >= 0.5) & (x.direction < 0)).sum()),
                        "studies_pp4_05": sorted(x[x.PP4 >= 0.5].study.unique()),
                        "max_study": x.sort_values("PP4").study.iloc[-1], "max_group": x.sort_values("PP4").group.iloc[-1]}
                    for g, x in C[C.gene != "SPP1"].groupby("gene")},
    "n_pp4_05_studies": int(cs[cs.PP4 >= 0.5].study.nunique()),
    "n_pp4_05_gtex": int(((cs.PP4 >= 0.5) & (cs.study == "GTEx_v10")).sum()),
}

# ---------------------------------------------------------------- regional panel and FinnGen window
reg = pd.read_csv(RES / "regional_tibial_artery.tsv.gz", sep="\t")
genes = pd.read_csv(RES / "genes_window.tsv", sep="\t").set_index("symbol")
fg = pd.read_csv(RES / "finngen_window.tsv", sep="\t").iloc[0]   # written by 03_cohorts.py
N["window"] = {"n_shared_tibial": int(len(reg)), "finngen_n_variants": int(fg.n_variants),
               "finngen_lead_rsid": fg.lead_rsid, "finngen_lead_p": float(fg.lead_p),
               "kb_to_spp1_start": (int(genes.loc["SPP1", "start"]) - 87853188) / 1000,
               "kb_to_mepe_end": (87853188 - int(genes.loc["MEPE", "end"])) / 1000}

# ---------------------------------------------------------------- cohorts
T = pd.read_csv(RES / "cohorts_rs1471401.tsv", sep="\t").set_index("cohort")
N["cohorts"] = {c: {k: (None if (isinstance(v, float) and np.isnan(v)) else
                        (float(v) if isinstance(v, (float, np.floating)) else
                         (int(v) if isinstance(v, (int, np.integer)) and not isinstance(v, bool) else v)))
                    for k, v in T.loc[c].items()} for c in T.index}
dstr = T.loc["AAAgen", "note"].split("direction string for A ")[1]
N["cohorts"]["AAAgen"]["n_cohorts"] = sum(ch in "+-" for ch in dstr)
N["cohorts"]["AAAgen"]["n_cohorts_G_raises"] = dstr.count("-")
N["cohorts"]["FinnGen"]["G_freq"] = float(T.loc["FinnGen", "note"].split()[-1])

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True, default=lambda o: o.item())
print(json.dumps(N, indent=1, sort_keys=True, default=lambda o: o.item()))
