"""Context for the PCYOX1 reading of plasma FAD.
  1. eQTLGen whole-blood cis-eQTLs for PCYOX1 at the two cis signals (direction of RNA against protein).
  2. Molar amount of circulating PCYOX1 (Human Protein Atlas release 26, plasma mass-spectrometry estimate) against
     published plasma FAD medians, assuming one non-covalently bound FAD per PCYOX1 monomer.
  3. LD between the instrument pairs (Ensembl REST, 1000 Genomes EUR).
  4. Every eQTLGen gene for rs72902450 (the second cis signal), to compare PCYOX1 with its neighbors.
Writes results/eqtlgen_pcyox1.tsv, results/eqtlgen_rs72902450.tsv, and results/context.json. Light step (about two
minutes for the eQTLGen scan).
"""
import gzip
import json
import math
import zipfile

import pandas as pd

from common import EQTLGEN, HPA, LD, RES

# ---------------------------------------------------------------- 1. eQTLGen
rows, rows2 = [], []
with gzip.open(EQTLGEN, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    for line in f:
        if "\tPCYOX1\t" not in line and "\trs72902450\t" not in line:
            continue
        x = dict(zip(hdr, line.rstrip("\n").split("\t")))
        if x["GeneSymbol"] == "PCYOX1" and x["SNP"] in ("rs2706762", "rs72902450"):
            rows.append(x)
        if x["SNP"] == "rs72902450":
            rows2.append(x)
eq = pd.DataFrame(rows)
if len(eq) != 2:
    raise SystemExit(f"expected two eQTLGen rows for PCYOX1, found {len(eq)}")
named = {"rs2706762": "T", "rs72902450": "T"}
eq["z_named"] = [float(z) if a == named[s] else -float(z) for s, a, z in zip(eq.SNP, eq.AssessedAllele, eq.Zscore)]
eq = eq.sort_values("SNP")
eq.to_csv(RES / "eqtlgen_pcyox1.tsv", sep="\t", index=False)
print(eq[["SNP", "AssessedAllele", "OtherAllele", "Zscore", "z_named", "Pvalue", "NrSamples"]].to_string())
# every gene with a cis-eQTL row for rs72902450, z aligned to its T allele, strongest first
eq2 = pd.DataFrame(rows2)
if len(eq2) == 0:
    raise SystemExit("no eQTLGen rows for rs72902450")
eq2["z_T"] = [float(z) if a == "T" else -float(z) for a, z in zip(eq2.AssessedAllele, eq2.Zscore)]
eq2 = eq2.assign(abs_z=eq2.z_T.abs()).sort_values(["abs_z", "GeneSymbol"], ascending=[False, True]).drop(columns="abs_z")
eq2.to_csv(RES / "eqtlgen_rs72902450.tsv", sep="\t", index=False)
print(eq2[["GeneSymbol", "AssessedAllele", "Zscore", "z_T", "Pvalue", "NrSamples"]].to_string())

# ---------------------------------------------------------------- 2. stoichiometry
with zipfile.ZipFile(HPA) as z:
    hpa = pd.read_csv(z.open(z.namelist()[0]), sep="\t", dtype=str)
ms = float(hpa.loc[hpa.Gene == "PCYOX1", "Blood concentration - Conc. blood MS [pg/L]"].iloc[0])
LENGTH, DA_PER_RESIDUE = 505, 110.0                      # UniProt Q9UHG3 length; average residue mass
nM = ms * 1e-12 / (LENGTH * DA_PER_RESIDUE) * 1e9
FAD_MEDIANS = {"Hustad 1999": 57.9, "Hustad 2002": 74.0}   # nmol/L, plasma total FAD (cited)
FAD_P5, FAD_P95 = 44.5, 78.1                              # Hustad 1999, 5th and 95th percentiles (cited)
sd_ln = (math.log(FAD_P95) - math.log(FAD_P5)) / (2 * 1.6449)
inst = pd.read_csv(RES / "clsa_instruments.tsv", sep="\t").set_index("rsid")
clsa_beta = -float(inst.loc["rs2706762", "beta"])        # CLSA FAD drop per T allele of rs2706762, SD units
drop = FAD_MEDIANS["Hustad 1999"] * (1 - math.exp(-clsa_beta * sd_ln))
ctx = {"hpa_pcyox1_pg_per_L": ms, "pcyox1_nM": nM,
       "share_of_fad": {k: nM / v for k, v in FAD_MEDIANS.items()},
       "sd_ln_fad_hustad1999": sd_ln, "implied_drop_nM_per_T": drop, "implied_drop_share_of_capacity": drop / nM}

# ---------------------------------------------------------------- 3. LD
ld = {}
for f in sorted(LD.glob("*.json")):
    j = json.load(open(f))
    ld[f.stem] = float(j[0]["r2"]) if j else None   # Ensembl returns nothing below its r2 reporting threshold of 0.05
ctx["ld_r2"] = ld
ctx["eqtlgen"] = {s: {"z": float(z), "n": int(n)} for s, z, n in zip(eq.SNP, eq.z_named, eq.NrSamples)}
ctx["eqtlgen_rs72902450_genes"] = [[g, float(z)] for g, z in zip(eq2.GeneSymbol, eq2.z_T)]   # strongest first
print(json.dumps(ctx, indent=1))
json.dump(ctx, open(RES / "context.json", "w"), indent=1, sort_keys=True)
