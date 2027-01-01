#!/usr/bin/env python3
"""Expression and protein annotation of rs2229540.

- GTEx v8 single-tissue cis-eQTLs (significant variant-gene pairs) for chr1_45566639_A_G_b38, from the GTEx portal
  API response saved by fetch_data.sh: tissues per gene and the sign of the normalized effect size (NES, for the G
  allele).
- Ensembl VEP for rs2229540 on the AKR1A1 canonical transcript: amino acid change, SIFT and PolyPhen predictions.
Writes results/gtex_rs2229540.tsv and results/numbers_gtex_vep.json.
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "akr1a1-polyols" / "dl"


def main():
    g = json.load(open(DL / "gtex" / "singleTissueEqtl_rs2229540_gtex_v8.json"))
    d = pd.DataFrame(g["data"])
    if d.empty:
        raise RuntimeError("GTEx API response has no eQTL rows")
    d = d[["geneSymbol", "gencodeId", "tissueSiteDetailId", "nes", "pValue"]].sort_values(
        ["geneSymbol", "tissueSiteDetailId"]).reset_index(drop=True)
    d.to_csv(RES / "gtex_rs2229540.tsv", sep="\t", index=False, float_format="%.6g")
    per = d.groupby("geneSymbol").agg(n_tissues=("tissueSiteDetailId", "nunique"), n_pos=("nes", lambda x: int((x > 0).sum())),
                                      min_p=("pValue", "min")).reset_index()
    out = {"gtex_genes": {r.geneSymbol: {"n_tissues": int(r.n_tissues), "n_nes_positive": int(r.n_pos),
                                         "min_p": float(r.min_p)} for r in per.itertuples()},
           "gtex_akr1a1_tissues": int(per.loc[per.geneSymbol == "AKR1A1", "n_tissues"].sum()),
           "gtex_n_tissues_any": int(d.tissueSiteDetailId.nunique()),
           "gtex_n_genes": int(len(per))}

    v = json.load(open(DL / "ensembl" / "vep_rs2229540.json"))
    tcs = [t for rec in v for t in rec.get("transcript_consequences", [])
           if t.get("gene_symbol") == "AKR1A1" and t.get("canonical") == 1 and t.get("variant_allele") == "G"]
    if len(tcs) != 1:
        raise RuntimeError(f"expected one canonical AKR1A1 consequence for allele G, found {len(tcs)}")
    t = tcs[0]
    out["vep"] = {"transcript": t["transcript_id"], "consequence": ";".join(t["consequence_terms"]),
                  "amino_acids": t.get("amino_acids"), "protein_start": t.get("protein_start"),
                  "codons": t.get("codons"), "sift": t.get("sift_prediction"), "sift_score": t.get("sift_score"),
                  "polyphen": t.get("polyphen_prediction"), "polyphen_score": t.get("polyphen_score")}
    json.dump(out, open(RES / "numbers_gtex_vep.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
