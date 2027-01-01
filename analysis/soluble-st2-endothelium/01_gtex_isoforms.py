"""GTEx v8 medians of IL1RL1 and its isoforms (GTEx portal API).

Outputs
  results/gtex_gene_medians.tsv   tissue, median TPM of IL1RL1, IL18R1, CDH5, PECAM1
  results/gtex_isoforms.tsv       tissue, summed IL1RL1 transcript medians, ST2L transcript median and share, coding
                                  soluble ST2 share, and the junction-level ST2L fraction (ST2L-only junction / shared
                                  upstream junction, read-count medians)
"""
import pandas as pd

from common import GTEX_TISSUES, JX_SHARED, JX_ST2L, JX_ST2L_DOWN, RES, SOLUBLE_CODING_TX, ST2L_TX, gtex_api, log

rows = {}
for sym in ["IL1RL1", "IL18R1", "CDH5", "PECAM1"]:
    for x in gtex_api(f"gene_median_{sym}"):
        rows.setdefault(x["tissueSiteDetailId"], {})[sym] = x["median"]
gm = pd.DataFrame(rows).T.loc[GTEX_TISSUES]
gm.index.name = "tissue"
gm.to_csv(RES / "gtex_gene_medians.tsv", sep="\t", float_format="%.6g")
log(gm.round(2))

tx = pd.DataFrame(gtex_api("transcript_median_IL1RL1"))
tx["tx"] = tx["transcriptId"].str.split(".").str[0]
jx = pd.DataFrame(gtex_api("junction_median_IL1RL1"))
out = []
for t in GTEX_TISSUES:
    d = tx[tx.tissueSiteDetailId == t]
    total = d["median"].sum()
    st2l = d.loc[d.tx == ST2L_TX, "median"].sum()
    sol = d.loc[d.tx.isin(SOLUBLE_CODING_TX), "median"].sum()
    j = jx[jx.tissueSiteDetailId == t].set_index("junctionId")["median"]
    out.append(dict(tissue=t, sum_tx_tpm=total, st2l_tpm=st2l, st2l_share=st2l / total, non_st2l_share=1 - st2l / total,
                    soluble_coding_share=sol / total, jx_st2l=j.get(JX_ST2L, 0.0), jx_shared=j.get(JX_SHARED, 0.0),
                    jx_st2l_frac=j.get(JX_ST2L, 0.0) / j.get(JX_SHARED, float("nan")),
                    jx_st2l_down_max_frac=max(j.get(k, 0.0) for k in JX_ST2L_DOWN) / j.get(JX_SHARED, float("nan")),
                    jx_st2l_down_min_frac=min(j.get(k, 0.0) for k in JX_ST2L_DOWN) / j.get(JX_SHARED, float("nan"))))
iso = pd.DataFrame(out)
iso.to_csv(RES / "gtex_isoforms.tsv", sep="\t", index=False, float_format="%.6g")
log(iso.round(4).to_string())
