"""Step 5: is the ADH1A splice allele the lead gluconate variant of the ADH cluster?

Reads the regional slices (rs28364331 +/- 250 kb) of CLSA plasma gluconate and GCKD urine gluconate, ranks variants
by P, and records the rank and z of rs28364331 (oriented to G), of ADH1B Arg48His (rs1229984, oriented to T), and of
the strongest common variant (minor-allele frequency >= 5%). Gene positions for the plot come from GENCODE v44.
Outputs: results/region_<tag>.tsv (position, P, z, frequency), results/region_summary.json, results/region_genes.tsv.
"""
import gzip
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import ADH1B, DL, PUBLIC, REGIONS, RES, SPLICE, write_tsv  # noqa: E402

GENES = ["ADH1A", "ADH1B", "ADH1C", "ADH4", "ADH5", "ADH6", "ADH7", "METAP1", "EIF4E", "TSPAN5", "C4orf17", "MTTP",
         "TRMT10A", "RAP1GDS1"]


def oriented(df, pos, ta, oa):
    r = df[(df["base_pair_location"] == pos) & (df["effect_allele"].isin([ta, oa])) & (df["other_allele"].isin([ta, oa]))]
    if r.empty:
        return None
    r = r.iloc[0]
    s = 1 if r["effect_allele"] == ta else -1
    return dict(z=float(s * r["beta"] / r["standard_error"]), p=float(r["p_value"]), rank=int(r["rank"]))


def main():
    summ = {}
    for tag, acc, ch, lo, hi in REGIONS:
        df = pd.read_csv(DL / "regions" / f"{tag}.tsv", sep="\t")
        df = df[(df["chromosome"].astype(str) == ch) & df["p_value"].notna() & (df["standard_error"] > 0)].copy()
        df = df.sort_values(["p_value", "base_pair_location"]).reset_index(drop=True)
        df["rank"] = range(1, len(df) + 1)
        df["neglog10p"] = -df["p_value"].clip(lower=1e-300).map(math.log10)
        df["maf"] = df["effect_allele_frequency"].map(lambda f: min(f, 1 - f))
        common = df[df["maf"] >= 0.05].iloc[0]
        lead = df.iloc[0]
        summ[tag] = dict(acc=acc, n_variants=int(len(df)), lead_rsid=str(lead["rsid"]), lead_pos=int(lead["base_pair_location"]),
                         splice=oriented(df, SPLICE[2], SPLICE[3], SPLICE[4]),
                         adh1b=oriented(df, ADH1B[2], ADH1B[3], ADH1B[4]),
                         top_common=dict(rsid=str(common["rsid"]), pos=int(common["base_pair_location"]),
                                         p=float(common["p_value"]), rank=int(common["rank"]),
                                         z_abs=float(abs(common["beta"] / common["standard_error"]))))
        write_tsv(df[["base_pair_location", "rsid", "effect_allele", "other_allele", "effect_allele_frequency", "beta",
                      "standard_error", "p_value", "neglog10p", "rank"]].sort_values("base_pair_location"),
                  RES / f"region_{tag}.tsv")
    genes = []
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            x = ln.split("\t", 9)
            if x[0] != "chr4" or x[2] != "gene":
                continue
            g = re.search(r'gene_name "([^"]+)"', x[8]).group(1)
            if g in GENES:
                genes.append(dict(gene=g, start=int(x[3]), end=int(x[4]), strand=x[6]))
    genes = pd.DataFrame(genes).sort_values("start").reset_index(drop=True)
    write_tsv(genes, RES / "region_genes.tsv")
    with open(RES / "region_summary.json", "w") as fo:
        json.dump(summ, fo, indent=1, sort_keys=True)
    print(json.dumps(summ, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
