"""Step 5. Blood cis-eQTLs of rs10774021 (eQTLGen, all genes at FDR < 0.05) and its linkage with rs11062102, the variant
of a published kidney tubulo-interstitial SLC6A13 eQTL. Writes results/eqtlgen_rs10774021.tsv and results/numbers_05.json."""
import csv
import gzip
import json

from common import DL, RES, write_json

F = DL / "eqtlgen" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
SNPS = {"rs10774021", "rs11062102"}
rows = []
with gzip.open(F, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    k = hdr.index("SNP")
    for line in fh:
        x = line.rstrip("\n").split("\t")
        if x[k] in SNPS:
            rows.append(dict(zip(hdr, x)))
if not rows:
    raise SystemExit("no eQTLGen rows for the SNPs")
rows.sort(key=lambda r: (r["SNP"], -abs(float(r["Zscore"])), r["GeneSymbol"]))
num = dict(eqtl={})
with open(RES / "eqtlgen_rs10774021.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["snp", "gene", "assessed_allele", "other_allele", "z", "z_T_or_C_aligned", "p"])
    for r in rows:
        # align to the allele on the metabolite-raising haplotype: rs10774021-T; rs11062102-C (r2 0.98, D' 1)
        hap = "T" if r["SNP"] == "rs10774021" else "C"
        s = 1 if r["AssessedAllele"] == hap else -1
        z = s * float(r["Zscore"])
        w.writerow([r["SNP"], r["GeneSymbol"], r["AssessedAllele"], r["OtherAllele"], r["Zscore"], f"{z:.4f}", r["Pvalue"]])
        num["eqtl"][f"{r['SNP']}::{r['GeneSymbol']}"] = dict(z_haplotype_allele=z, z_assessed=float(r["Zscore"]),
                                                             assessed=r["AssessedAllele"])
ld = json.load(open(DL / "ensembl" / "ld_post_rs11062102.json"))[0]
num["ld_rs10774021_rs11062102"] = dict(r2=float(ld["r2"]), d_prime=float(ld["d_prime"]))
num["slc6a13_in_eqtlgen"] = any(r["GeneSymbol"] == "SLC6A13" for r in rows)
write_json(num, RES / "numbers_05.json")
for k2, v in num["eqtl"].items():
    print(k2, round(v["z_haplotype_allele"], 2))
print(num["ld_rs10774021_rs11062102"], num["slc6a13_in_eqtlgen"])
