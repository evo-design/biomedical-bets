"""Step 4: GTEx v8 eQTL statistics for the ZNF675 alleles, and mouse orthologs from Ensembl (light).

GTEx: normalized effect sizes (NES, per alternative allele) of rs8102710-T and rs4932922-A on ZNF675 (cis) and CNDP1
(trans) in liver and 13 brain tissues, and of the strongest plasma CNDP1 cis-pQTL lead on liver CNDP1 RNA (a check
that a variant known to change plasma CNDP1 is visible in liver RNA at this sample size). Effects are also expressed
per standard deviation of the expression values returned by the API.
Ensembl: mouse orthologs of human ZNF675 and CNDP1.

Writes results/gtex_eqtl.tsv and results/species.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import json  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import DL, GTEX, RES, gtex, write_tsv  # noqa: E402

rows = []
for f in sorted(GTEX.glob("*.json")):
    d = gtex(f.name)
    sd = float(np.std(d["data"], ddof=1)) if d.get("data") else np.nan
    n = d["hetCount"] + d["homoAltCount"] + d["homoRefCount"]
    gene, rest = f.stem.split("_", 1)
    tissue, tag = rest.rsplit("_", 1)
    rows.append(dict(gene=gene, tissue=tissue, allele=tag, variant=d["variantId"], n=n, maf=d["maf"], nes=d["nes"],
                     se=d["error"], t=d["tStatistic"], p=d["pValue"], sd_expr=sd, beta_sd=d["nes"] / sd,
                     se_sd=d["error"] / sd))
g = pd.DataFrame(rows)
g["brain"] = g.tissue.str.startswith("Brain")
g = g.sort_values(["gene", "allele", "brain", "tissue"]).reset_index(drop=True)
write_tsv(g, RES / "gtex_eqtl.tsv")

sp = []
for gene in ("ZNF675", "CNDP1"):
    d = json.loads((DL / "ensembl" / f"homology_{gene}_mouse.json").read_text())["data"]
    hom = [h for x in d for h in x["homologies"]]
    sp.append(dict(gene=gene, n_mouse_orthologs=len(hom),
                   types=";".join(sorted({h["type"] for h in hom})) or "none",
                   mouse_ids=";".join(sorted(h["target"]["id"] for h in hom)),
                   pct_id=";".join(str(round(h["source"]["perc_id"])) for h in hom)))
rel = json.loads((DL / "ensembl" / "info_data.json").read_text())["releases"]
sp = pd.DataFrame(sp).assign(ensembl_release=rel[0])
write_tsv(sp, RES / "species.tsv")
pd.set_option("display.width", 250)
print(g[["gene", "tissue", "allele", "n", "nes", "se", "p", "beta_sd"]].to_string(index=False))
print(sp.to_string(index=False))
