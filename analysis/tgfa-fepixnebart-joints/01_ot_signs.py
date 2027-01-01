"""Direction of effect in Open Targets colocalizations between TGFA QTLs and osteoarthritis or hip joint-space GWAS.

Input: the colocalization pairs fetched by fetch_ot_coloc.py (one row per GWAS credible set x TGFA QTL credible set).
For each pair, own_sign = sign(GWAS beta x QTL beta) at the shared variant with the largest product of posterior
probabilities. For osteoarthritis, -1 means the allele that raises TGFA lowers disease risk (lower TGFA goes with more
disease). For hip minimal joint-space width, +1 means the allele that raises TGFA widens the joint space (lower TGFA
goes with a narrower joint). Pairs with H4 >= 0.8 are counted. Open Targets types gene-level (_ge_), exon-level
(_exon_), and transcript-usage (_tx_) QTLs all as "eqtl"; the quantification is read from qtl_study and reported.
Outside testis every colocalizing eQTL is gene- or exon-level expression; in testis every one is the transcript-usage
QTL of a single TGFA isoform (ENST00000418333), the share of TGFA transcripts from that isoform rather than total
expression. Testis is kept apart for that reason (the gene-level testis eQTL is a distinct signal that does not
colocalize; see 02_coloc.py). The script stops if this composition changes.
Output: results/ot_signs.json.
"""
import json

import numpy as np
import pandas as pd

from common import COMPOSITE_RE, IN, OA_RE, OT_VERSION, RES, log

meta = json.loads((IN / "ot" / "ot_tgfa_coloc.meta.json").read_text())
if meta.get("data_version") != OT_VERSION:
    raise RuntimeError(f"Open Targets data version {meta.get('data_version')!r} in the cached table, expected {OT_VERSION}")
d = pd.read_csv(IN / "ot" / "ot_tgfa_coloc.tsv", sep="\t")
d["testis"] = d.qtl_biosample.fillna("").str.contains("testis", case=False)
d["cls"] = np.where(d.gwas_trait.str.contains("joint space", case=False), "JSW",
                    np.where(d.gwas_trait.str.contains(OA_RE), "OA", "other"))
d["quant"] = d.qtl_study.str.extract(r"_(ge|exon|tx|txrev|majiq|leafcutter)_", expand=False).fillna("other")
s = d[d.h4 >= 0.8].copy()
eq = s[(s.qtl_type == "eqtl") & (s.cls != "other")]
if not (set(eq[~eq.testis].quant) <= {"ge", "exon"} and set(eq[eq.testis].quant) <= {"tx"}):
    raise RuntimeError(f"unexpected eQTL quantifications: {eq.groupby(['testis', 'quant']).size().to_dict()}")
out = dict(ot_data_version=meta["data_version"], n_pairs=len(d), n_pairs_h4=len(s), n_gwas_h4=int(s.gwas_study.nunique()))


def signs(x):
    v = x.own_sign
    return dict(n=len(x), minus=int((v == -1).sum()), plus=int((v == 1).sum()), unsigned=int(v.isna().sum()),
                n_gwas=int(x.gwas_study.nunique()), n_biosamples=int(x.qtl_biosample.nunique()))


for cls in ["OA", "JSW"]:
    for tis in [False, True]:
        x = s[(s.cls == cls) & (s.testis == tis) & (s.qtl_type == "eqtl")]
        out[f"{cls}_{'testis' if tis else 'nontestis'}_eqtl"] = signs(x)
oa = s[(s.cls == "OA") & ~s.testis & (s.qtl_type == "eqtl")]
out["OA_nontestis_by_quant"] = {q: signs(x) for q, x in oa.groupby("quant")}
out["OA_nontestis_projects"] = oa.qtl_project.value_counts().to_dict()
out["OA_nontestis_biosamples"] = oa.qtl_biosample.value_counts().to_dict()
opp = oa[oa.own_sign == 1]
out["OA_opposite_studies"] = opp.gwas_study.value_counts().to_dict()
out["OA_opposite_traits"] = opp.gwas_trait.value_counts().to_dict()
rest = oa[~oa.gwas_study.isin(opp.gwas_study.unique())]
out["OA_nontestis_without_opposite_study"] = signs(rest)
out["OA_nontestis_finngen"] = signs(oa[oa.gwas_project == "FINNGEN_R12"])
# sensitivity: drop composite traits (osteoarthritis or another condition)
comp = oa.gwas_trait.str.contains(COMPOSITE_RE)
out["OA_composite_traits"] = oa[comp].groupby(["gwas_study", "gwas_trait"]).size().reset_index(name="n") \
    .to_dict(orient="records")
out["OA_composite"] = signs(oa[comp])
out["OA_nontestis_without_composites"] = signs(oa[~comp])
# per-biosample counts for the figure
out["OA_by_biosample"] = {b: signs(x) for b, x in oa.groupby("qtl_biosample")}
tes = s[(s.cls == "OA") & s.testis & (s.qtl_type == "eqtl")]
out["OA_testis_eqtl"] = signs(tes)
out["OA_testis_eqtl_studies"] = sorted(tes.qtl_study.unique())
out["OA_testis_eqtl_h4_max"] = float(tes.h4.max())
# hip joint space: the strongest colocalization
j = s[(s.cls == "JSW") & ~s.testis & (s.qtl_type == "eqtl")].sort_values("h4", ascending=False)
top = j.iloc[0]
out["JSW_top"] = dict(h4=float(top.h4), qtl_project=top.qtl_project, qtl_biosample=top.qtl_biosample,
                      gwas_study=top.gwas_study, gwas_trait=top.gwas_trait, gwas_p=float(top.gwas_p),
                      gwas_n=int(top.gwas_n), shared_variant=top.shared_variant,
                      shared_qtl_beta=float(top.shared_qtl_beta), shared_gwas_beta=float(top.shared_gwas_beta),
                      own_sign=int(top.own_sign))
out["JSW_gwas_studies"] = j.groupby("gwas_study").agg(n=("h4", "size"), n_samples=("gwas_n", "first"),
                                                      p=("gwas_p", "min")).reset_index().to_dict(orient="records")
o = s[s.cls == "OA"]
best = o.loc[o.gwas_p.idxmin()]
hip = o[o.gwas_trait.str.contains("hip|coxarthrosis", case=False)]
bh = hip.loc[hip.gwas_p.idxmin()]
out["OA_best_p"] = dict(p=float(best.gwas_p), study=best.gwas_study, trait=best.gwas_trait)
out["OA_best_hip_p"] = dict(p=float(bh.gwas_p), study=bh.gwas_study, trait=bh.gwas_trait)
# the own sign agrees with Open Targets' betaRatioSignAverage for every signed OA or joint-space eQTL pair
sg = s[(s.cls != "other") & s.own_sign.notna() & (s.qtl_type == "eqtl")]
out["own_vs_ot_sign_agree"] = int((np.sign(sg.betaRatioSignAverage) == sg.own_sign).sum())
out["own_vs_ot_sign_n"] = len(sg)
(RES / "ot_signs.json").write_text(json.dumps(out, indent=1, default=str))
for k in ["OA_nontestis_eqtl", "OA_nontestis_without_opposite_study", "OA_nontestis_finngen", "JSW_nontestis_eqtl",
          "OA_testis_eqtl", "JSW_top", "OA_best_hip_p", "OA_opposite_studies"]:
    log(k, out[k])
