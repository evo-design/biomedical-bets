"""Step 1: HLA allele dosages in 1000 Genomes and their correlation (r) with every MHC SNP.

Inputs (DL/kg): 1000 Genomes phase 3 MHC genotypes (GRCh37), the sample panel and the HLA types of Abi-Rached et al.
(2018); DL/chain: UCSC hg19ToHg38 chain. Outputs:
  DL/ld/eur.npz         503 European samples: SNP positions (GRCh37 and GRCh38), alleles, ALT frequency, r(SNP, marker)
  DL/ld/eur_typed.npz   the 387 European samples with complete two-field DRB1 and DQB1 types (for haplotype fits)
  DL/ld/afr_1302.tsv.gz 504 continental African samples: r(SNP, DRB1*13:02)
  results/hla_markers_eur.tsv, results/ld_summary.json
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DL, LD, RES, AFR_POPS, MHC37, ChainLift, read_panel_and_hla, read_vcf, hla_markers, corr_rows,  # noqa: E402
                    corr_matrix, dump, dqb1_residue_map, dqb1_residue_dosage)

LD.mkdir(parents=True, exist_ok=True)
panel, hla = read_panel_and_hla()
eur = set(panel.loc[panel["super_pop"] == "EUR", "sample"])
afr = set(panel.loc[panel["pop"].isin(AFR_POPS), "sample"])


def complete(s):
    v = [hla.loc[s, c] for c in ("HLA-DRB1 1", "HLA-DRB1 2", "HLA-DQB1 1", "HLA-DQB1 2")]
    return all(isinstance(x, str) and x.strip() and "/" not in x and ":" in x for x in v)


eur_typed = {s for s in eur if s in hla.index and complete(s)}
V = read_vcf({"eur": eur, "afr": afr, "eur_typed": eur_typed})
lift = ChainLift(DL / "chain" / "hg19ToHg38.over.chain.gz", "chr6", MHC37[0] - 1_000_000, MHC37[1] + 1_000_000)
summary = {}

for key, fname in (("eur", "eur"), ("eur_typed", "eur_typed")):
    v = V[key]
    M = hla_markers(v["samples"])
    # Krishna et al.'s conditional IL-1 alpha signal is the DQB1 position 71 marker for alanine or aspartate
    # (AA_DQB1_71_..._AD); its dosage comes from the residue of each DQB1 allele in the IPD-IMGT/HLA alignment
    M["DQB1_aa71_AD"] = dqb1_residue_dosage(v["samples"], "AD", 71)
    names = sorted(M)
    R = corr_matrix(v["G"], np.column_stack([M[k] for k in names])).astype(np.float32)
    pos38 = lift.convert(v["pos37"])
    np.savez_compressed(LD / f"{fname}.npz", pos37=v["pos37"], pos38=pos38, ref=v["ref"], alt=v["alt"],
                        af=v["G"].mean(1) / 2, R=R, names=np.array(names))
    y1302, y0604 = M["DRB1*13:02"], M["DQB1*06:04"]
    summary[key] = {"n_samples": len(v["samples"]), "n_snps": int(len(v["pos37"])), "n_markers": len(names),
                    "n_unlifted": int((pos38 < 0).sum()),
                    "freq_DRB1_1302": float(y1302.mean() / 2), "freq_DQB1_0604": float(y0604.mean() / 2),
                    "r_DRB1_1302_DQB1_0604": float(np.corrcoef(y1302, y0604)[0, 1])}
    if key == "eur":
        mk = pd.DataFrame({"marker": names, "freq": [M[k].mean() / 2 for k in names],
                           "r_with_DRB1_1302": [np.corrcoef(M[k], y1302)[0, 1] for k in names],
                           "r_with_DQB1_0604": [np.corrcoef(M[k], y0604)[0, 1] for k in names]})
        mk.to_csv(RES / "hla_markers_eur.tsv", sep="\t", index=False, float_format="%.6g")
        # residue at DQB1 position 71 of every two-field DQB1 type in the European panel
        rmap, _ = dqb1_residue_map(71)
        hl = hla.reindex(v["samples"])
        ty = pd.concat([hl["HLA-DQB1 1"], hl["HLA-DQB1 2"]]).dropna().astype(str).str.strip().str.replace("*", "", regex=False)
        cnt = ty.value_counts()
        pd.DataFrame({"dqb1_type": cnt.index, "n_haplotypes": cnt.values,
                      "residue_71": ["/".join(sorted({rmap.get(t.split(":")[0] + ":" + a, "?") for a in t.split(":")[1].split("/")}))
                                     if ":" in t else "?" for t in cnt.index]}).sort_values("dqb1_type").to_csv(
            RES / "dqb1_residue71_eur.tsv", sep="\t", index=False)
        # DQB1 alleles on DRB1*13:02 carriers' chromosomes (descriptive)
        hl = hla.reindex(v["samples"])
        d1, d2 = hl["HLA-DRB1 1"].str[:5], hl["HLA-DRB1 2"].str[:5]
        car = hl[(d1 == "13:02") | (d2 == "13:02")]
        summary[key]["n_DRB1_1302_carriers"] = int(len(car))
    print(key, summary[key], flush=True)

v = V["afr"]
Ma = hla_markers(v["samples"], min_freq=0.0)
y = Ma["DRB1*13:02"]
pd.DataFrame({"pos37": v["pos37"], "pos38": lift.convert(v["pos37"]), "ref": v["ref"], "alt": v["alt"],
              "af": (v["G"].mean(1) / 2).round(6), "r1302": corr_rows(v["G"], y).round(6)}).to_csv(
    LD / "afr_1302.tsv.gz", sep="\t", index=False)
summary["afr"] = {"n_samples": len(v["samples"]), "n_snps": int(len(v["pos37"])), "freq_DRB1_1302": float(y.mean() / 2)}
print("afr", summary["afr"], flush=True)
dump(summary, RES / "ld_summary.json")
