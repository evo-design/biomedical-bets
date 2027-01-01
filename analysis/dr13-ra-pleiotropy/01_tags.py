"""Step 1. HLA-DRB1 and HLA-DQB1 alleles in 503 European 1000 Genomes samples: the best tag SNP of each allele among
SNPs present in the DBDS anti-IL-1alpha IgG GWAS, and that tag's anti-IL-1alpha z aligned to the allele; plus linkage
and DBDS values at the three SNPs read in every cohort.

Rules. SNPs: biallelic, minor allele frequency >= 0.5% in the 503 samples, lifted to GRCh38 and matched to DBDS rows
by position and allele pair, palindromic pairs dropped. Best tag: the SNP with the largest r^2 with the allele (first
maximum in 1000 Genomes order). Aligned z: DBDS z of the tag's alt allele times the sign of its r with the allele, so
positive means carriers of the HLA allele have more antibody.

Writes results/allele_tags.tsv, results/snp_ld.tsv, results/dbds_snps.tsv and results/tags_summary.json.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import DL, PALINDROMIC, RES, SNPS, ChainLift, class2_alleles, corr_with, dump, european_samples, read_vcf  # noqa: E402

eur, hla = european_samples()
pos37, ref, alt, vcf_id, G = read_vcf(eur)
print(f"{len(eur)} European samples, {len(pos37)} SNPs", flush=True)
pos38 = ChainLift(DL / "chain" / "hg19ToHg38.over.chain.gz").convert(pos37)
pal = np.array([(a, b) in PALINDROMIC for a, b in zip(ref, alt)])
markers, minfo = class2_alleles(eur, hla)
print(f"{len(markers)} DRB1/DQB1 alleles with frequency >= 1%", flush=True)

# ---- DBDS anti-IL-1alpha IgG, matched to 1000 Genomes by GRCh38 position and alleles (z of the 1000 Genomes alt allele)
d = pd.read_csv(DL / "dbds" / "IL1a_mhc.tsv.gz", sep="\t", dtype={"variant_id": str})
d["z"] = d["beta"] / d["standard_error"]
key = {(int(p), r, a): i for i, (p, r, a) in enumerate(zip(pos38, ref, alt)) if p > 0}
zalt = np.full(len(pos37), np.nan)
dbds_row = np.full(len(pos37), -1)
for j, r in enumerate(d.itertuples(index=False)):
    p, ea, oa = int(r.base_pair_location), str(r.effect_allele), str(r.other_allele)
    i = key.get((p, oa, ea))
    if i is not None:
        zalt[i] = r.z; dbds_row[i] = j
        continue
    i = key.get((p, ea, oa))
    if i is not None:
        zalt[i] = -r.z; dbds_row[i] = j
ok = ~np.isnan(zalt) & ~pal
print(f"{int((~np.isnan(zalt)).sum())} SNPs matched to DBDS, {int(ok.sum())} after dropping palindromic pairs", flush=True)

rows, R = [], {}
for name, dose in markers.items():
    r = corr_with(G, dose)
    R[name] = r
    r2 = np.where(ok, r ** 2, -1)
    j = int(np.argmax(r2))
    drow = d.iloc[dbds_row[j]]
    rsid = str(vcf_id[j])
    rows.append(dict(allele=name, locus=name.split("*")[0], freq=minfo[name]["freq"], n_typed=minfo[name]["n_typed"],
                     tag=rsid, pos37=int(pos37[j]), pos38=int(pos38[j]), ref=ref[j], alt=alt[j], r=float(r[j]),
                     r2=float(r2[j]), aligned_z=float(zalt[j] * np.sign(r[j])),
                     n_ties=int((r2 >= r2[j] - 1e-9).sum()), dbds_id=str(drow["variant_id"]),
                     dbds_ea=drow["effect_allele"], dbds_oa=drow["other_allele"], dbds_info=float(drow["info"]),
                     same_id=bool(rsid == str(drow["variant_id"]))))
tags = pd.DataFrame(rows).sort_values("aligned_z", ascending=False)
tags.to_csv(RES / "allele_tags.tsv", sep="\t", index=False, float_format="%.6g")
print(tags[["allele", "freq", "tag", "pos38", "r2", "aligned_z", "same_id"]].to_string(index=False), flush=True)

# ---- the three SNPs: alt-allele frequency and r with DRB1*13:02 and DRB1*13:01, and their DBDS rows
ld_rows, db_rows = [], []
for rs, s in SNPS.items():
    i = np.where((pos37 == s["pos37"]) & (ref == s["ref"]) & (alt == s["alt"]))[0]
    if len(i) != 1:
        raise SystemExit(f"{rs}: {len(i)} rows in the 1000 Genomes extract")
    i = int(i[0])
    g = G[i]
    for al in ["DRB1*13:02", "DRB1*13:01", "DQB1*06:04"]:
        dose = markers[al]
        okk = ~np.isnan(dose)
        both = int(((g > 0) & (dose > 0) & okk).sum())
        ld_rows.append(dict(snp=rs, counted=s["alt"], alt_freq=float(g.mean() / 2), allele=al, r=float(R[al][i]),
                            allele_carriers=int((dose[okk] > 0).sum()), carriers_of_both=both))
    ea, oa = d["effect_allele"], d["other_allele"]
    h = d[(d["base_pair_location"] == s["pos38"])
          & (((ea == s["alt"]) & (oa == s["ref"])) | ((ea == s["ref"]) & (oa == s["alt"])))]
    if len(h) != 1:
        raise SystemExit(f"{rs}: {len(h)} DBDS rows")
    h = h.iloc[0]
    sgn = 1 if h["effect_allele"] == s["alt"] else -1
    db_rows.append(dict(snp=rs, counted=s["alt"], beta=sgn * h["beta"], se=h["standard_error"],
                        z=sgn * h["z"], p=h["p"], n=int(h["n"]), info=h["info"],
                        counted_freq=h["effect_allele_frequency"] if sgn == 1 else 1 - h["effect_allele_frequency"]))
ld = pd.DataFrame(ld_rows)
db = pd.DataFrame(db_rows)
ld.to_csv(RES / "snp_ld.tsv", sep="\t", index=False, float_format="%.6g")
db.to_csv(RES / "dbds_snps.tsv", sep="\t", index=False, float_format="%.6g")
print(ld.to_string(index=False)); print(db.to_string(index=False))

lead = d.loc[d["p"].idxmin()]
dump({"n_eur": len(eur), "n_snps": int(len(pos37)), "n_matched": int(ok.sum()), "n_alleles": len(markers),
      "dbds_mhc_lead": {"id": lead["variant_id"], "pos38": int(lead["base_pair_location"]), "p": float(lead["p"]),
                        "z": float(lead["z"])}}, RES / "tags_summary.json")
print("tags written", flush=True)
