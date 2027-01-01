"""DR3 and the lysosome-pathway proteins in three SomaScan cohorts: AGES and INTERVAL (GWAS Catalog summary statistics,
extended MHC and cis windows from 00_extract_regions.py) and Fenland (look-up of the DR3 tag rs2187668).

Inputs : DATA/dr3-lysosomal-proteins/sumstats/<protein>__<study>__<accession>.tsv.gz (11 aptamer files; GRCh37)
         DATA/dr3-lysosomal-proteins/fenland/fenland_rs2187668.tsv
         results/dr3_tags_1000g.tsv.gz (03_dr3_tags.py)
Outputs: results/somascan_aptamers.tsv  per aptamer file: MHC minimum p and its lead SNP (with its 1000 Genomes European
                                        r with DR3), cis minimum p and cis validity (cis p < 1e-6), the z of the
                                        rs2187668 T allele, and the correlation across MHC SNPs between z (alt allele)
                                        and the SNP's r with DR3
         results/zprofile_corr.tsv      pairwise correlations of MHC z-profiles within a cohort (rule below) and the
                                        number of SNPs used, for four aptamer sets
         results/zr_dr3_snps.tsv.gz     per aptamer and MHC SNP in 1000 Genomes: z (alt allele) and r with DR3
         results/fenland_rs2187668.tsv  Fenland effect (SD per T allele), SE, z and p for six aptamers
z-profile rule (as set for the original replication test): one aptamer per protein; SNPs in chr6:28,477,797-33,448,354
present in every file of the set and with p < 1e-3 for at least one protein; alleles aligned (z of the alphabetically
first allele); Pearson correlation of z between proteins; the summary is the median of the pairwise values. In AGES the
original test used the CTSC aptamer with the smallest MHC p (GCST90088249, which lacks a cis association); the set
with the cis-valid CTSC aptamer (GCST90087643) is also reported.
"""
import gzip
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "dr3-lysosomal-proteins"
RES = HERE / "results"
MHC = (28477797, 33448354)
TAG = 32605884  # rs2187668, C/T, GRCh37
CIS_P = 1e-6
SETS = {
    "AGES": ["ADA2__AGES_Soma__GCST90089276", "CPVL__AGES_Soma__GCST90090364", "CTSC__AGES_Soma__GCST90088249",
             "IGF2R__AGES_Soma__GCST90088485", "RNASE6__AGES_Soma__GCST90089118"],
    "AGES_cis_valid_CTSC": ["ADA2__AGES_Soma__GCST90089276", "CPVL__AGES_Soma__GCST90090364",
                            "CTSC__AGES_Soma__GCST90087643", "IGF2R__AGES_Soma__GCST90088485",
                            "RNASE6__AGES_Soma__GCST90089118"],
    "INTERVAL": ["ADA2__INTERVAL_Soma__GCST90240191", "CPVL__INTERVAL_Soma__GCST90242371",
                 "CTSC__INTERVAL_Soma__GCST90240914", "IGF2R__INTERVAL_Soma__GCST90240631",
                 "RNASE6__INTERVAL_Soma__GCST90242668"],
    "INTERVAL_cis_valid": ["ADA2__INTERVAL_Soma__GCST90240191", "IGF2R__INTERVAL_Soma__GCST90240631",
                           "RNASE6__INTERVAL_Soma__GCST90242668"],
}
FENLAND = {"16057_6": "IGF2R", "6077_63": "ADA2", "5646_20": "RNASE6", "16913_8": "RNASET2", "8891_7": "CPVL",
           "3178_5": "CTSC"}


def load(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    for c in ["beta", "standard_error", "p_value", "base_pair_location"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["effect_allele"] = df["effect_allele"].str.upper()
    df["other_allele"] = df["other_allele"].str.upper()
    df["z"] = df["beta"] / df["standard_error"]
    return df


tags = pd.read_csv(RES / "dr3_tags_1000g.tsv.gz", sep="\t")
tags["key"] = tags["pos_grch37"].astype(str) + ":" + [
    "".join(sorted(a + b)) for a, b in zip(tags["ref"], tags["alt"])]
tags = tags.drop_duplicates("key", keep=False).set_index("key")

files = sorted(p for p in (OWN / "sumstats").glob("*.tsv.gz"))
if len(files) != 11:
    raise RuntimeError(f"expected 11 aptamer files, found {len(files)}")
rows, mhc, snp_rows = [], {}, []
for f in files:
    name = f.name.replace(".tsv.gz", "")
    prot, cohort, acc = name.split("__")
    df = load(f)
    m = df[(df["region"] == "mhc") & df["base_pair_location"].between(*MHC)].copy()
    c = df[df["region"] == "cis"]
    if m.empty or c.empty:
        raise RuntimeError(f"empty MHC or cis rows in {f}")
    t = m[m["base_pair_location"] == TAG]
    if len(t) != 1:
        raise RuntimeError(f"rs2187668 not found once in {f}")
    t = t.iloc[0]
    if {t.effect_allele, t.other_allele} != {"C", "T"}:
        raise RuntimeError(f"unexpected rs2187668 alleles in {f}")
    z_t = t.z if t.effect_allele == "T" else -t.z
    m["key"] = m["base_pair_location"].astype(int).astype(str) + ":" + [
        "".join(sorted(a + b)) for a, b in zip(m["effect_allele"], m["other_allele"])]
    m["zA"] = np.where(m["effect_allele"] < m["other_allele"], m["z"], -m["z"])
    mhc[name] = m.drop_duplicates("key").set_index("key")[["zA", "p_value", "base_pair_location"]]
    lead = m.loc[m["p_value"].idxmin()]
    j = m.drop_duplicates("key").set_index("key").join(tags, how="inner")
    j["z_alt"] = np.where(j["effect_allele"] == j["alt"], j["z"], -j["z"])
    lead_r = float(tags.loc[lead.key, "r_alt_dr3"]) * (1 if lead.effect_allele == tags.loc[lead.key, "alt"] else -1) \
        if lead.key in tags.index else float("nan")
    rows.append({"protein": prot, "cohort": cohort.replace("_Soma", ""), "accession": acc, "n_mhc": len(m),
                 "mhc_min_p": float(lead.p_value), "mhc_lead_pos": int(lead.base_pair_location),
                 "mhc_lead_effect_allele": lead.effect_allele, "mhc_lead_z": float(lead.z),
                 "mhc_lead_r_dr3": lead_r,
                 "cis_min_p": float(c["p_value"].min()), "cis_valid": bool(c["p_value"].min() < CIS_P),
                 "rs2187668_z_T": float(z_t), "n_snps_1000g": len(j),
                 "corr_z_r_dr3": float(np.corrcoef(j["z_alt"], j["r_alt_dr3"])[0, 1])})
    for k, r in j.iterrows():
        snp_rows.append((name, r["rsid"], int(r["base_pair_location"]), round(float(r["z_alt"]), 4),
                         round(float(r["r_alt_dr3"]), 4)))
apt = pd.DataFrame(rows)
apt.to_csv(RES / "somascan_aptamers.tsv", sep="\t", index=False, float_format="%.6g")

corr_rows = []
for label, names in SETS.items():
    common = sorted(set.intersection(*[set(mhc[n].index) for n in names]))
    P = pd.DataFrame({n: mhc[n].loc[common, "p_value"] for n in names})
    Z = pd.DataFrame({n: mhc[n].loc[common, "zA"] for n in names})
    sel = (P < 1e-3).any(axis=1)
    C = Z[sel].corr()
    vals = []
    for a, b in combinations(names, 2):
        vals.append(C.loc[a, b])
        corr_rows.append({"set": label, "protein_a": a.split("__")[0], "protein_b": b.split("__")[0],
                          "r": float(C.loc[a, b]), "n_snps": int(sel.sum()), "n_common": len(common)})
    corr_rows.append({"set": label, "protein_a": "median", "protein_b": "median", "r": float(np.median(vals)),
                      "n_snps": int(sel.sum()), "n_common": len(common)})
    print(f"{label}: common {len(common)}, selected {int(sel.sum())}, median r {np.median(vals):.4f}")
pd.DataFrame(corr_rows).to_csv(RES / "zprofile_corr.tsv", sep="\t", index=False, float_format="%.6g")

with gzip.GzipFile(RES / "zr_dr3_snps.tsv.gz", "wb", mtime=0) as gz:
    gz.write(b"aptamer\trsid\tpos_grch37\tz_alt\tr_alt_dr3\n")
    for r in snp_rows:
        gz.write(("\t".join(map(str, r)) + "\n").encode())

fl = pd.read_csv(OWN / "fenland" / "fenland_rs2187668.tsv", sep="\t", dtype={"Somamer": str})
if set(fl["Somamer"]) != set(FENLAND) or not (fl["Allele1"].str.upper() == "T").all():
    raise RuntimeError("unexpected Fenland look-up rows")
fl = pd.DataFrame({"protein": fl["Somamer"].map(FENLAND), "aptamer": fl["Somamer"], "effect_sd_T": fl["Effect"],
                   "se": fl["StdErr"], "z": fl["Effect"] / fl["StdErr"], "p": fl["Pvalue"],
                   "n": fl["TotalSampleSize"], "freq_T": fl["Freq1"]})
fl.to_csv(RES / "fenland_rs2187668.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(apt.drop(columns=["n_mhc"]).to_string())
print(fl.to_string())
