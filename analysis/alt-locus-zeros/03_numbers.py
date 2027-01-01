"""Collect every number shown on the page into numbers.json (from results/*.json)."""
import json

import pandas as pd

from common import HERE, RES

t = json.load(open(RES / "tables.json"))
a = json.load(open(RES / "altloci.json"))
r3 = lambda x: round(x, 3)  # noqa: E731


def test(d):
    return {"alt_lost": d["alt_lost"], "alt_n": d["alt_n"], "other_lost": d["other_lost"], "other_n": d["other_n"],
            "pct_alt": round(100 * d["frac_alt"], 1), "pct_other": round(100 * d["frac_other"], 1),
            "ratio": round(d["ratio"], 1)}


kg = {}
for g, v in t["key_genes"].items():
    kg[g] = {"deposited": v["deposited_total_92"], "deposited_detected": v["deposited_detected_92"],
             "ncbi": v["ncbi_total_91"], "ncbi_detected": v["ncbi_detected_91"],
             "pct_kept": round(100 * v["deposited_total_92"] / v["ncbi_total_91"], 0) if v["ncbi_total_91"] else None}
kg["TNF"]["ncbi_per_sample"] = round(t["key_genes"]["TNF"]["ncbi_total_91"] / t["ncbi_samples"], 1)
n = {
    "tables": {"deposited_genes": t["deposited_genes"], "deposited_samples": t["deposited_samples"],
               "ncbi_ids": t["ncbi_genes_raw"], "ncbi_samples": t["ncbi_samples"], "shared": t["shared_symbols"],
               "expressed": t["expressed"], "expressed_lost": t["expressed_lost"], "min_counts": 1000, "fold": 10,
               "patients": t["patients"], "weeks": t["weeks"], "ensembl_release": 76, "depth_ratio": round(t["depth_ratio"], 2)},
    "key_genes": kg,
    "band_6p21": {"lost": t["band_6p21"]["in_lost"], "n": t["band_6p21"]["in_n"], "other_lost": t["band_6p21"]["out_lost"],
                  "other_n": t["band_6p21"]["out_n"], "OR": round(t["band_6p21"]["OR"], 1),
                  "P": float(f"{t['band_6p21']['P']:.2g}")},
    "subbands": {k.replace("sub_", ""): v for k, v in t.items() if k.startswith("sub_6p21")},
    "e76": {"scaffolds": a["e76"]["alt_scaffolds"], "mhc_scaffolds": a["e76"]["mhc_scaffolds"],
            "genome_wide": test(a["e76"]["genome_wide"]), "excluding_6p21": test(a["e76"]["excluding_6p21"]),
            "only_6p21": test(a["e76"]["only_6p21"]), "lost_total": a["e76"]["lost_total"], "expressed_mapped": a["e76"]["expressed_mapped"],
            "lost_with_alt": a["e76"]["lost_with_alt"], "lost_without_alt": a["e76"]["lost_total"] - a["e76"]["lost_with_alt"]},
    "e85": {"release": 85, "genome_wide": test(a["e85"]["genome_wide"]), "excluding_6p21": test(a["e85"]["excluding_6p21"])},
}
# where the alternate-locus losses outside 6p21 lie, and the test with 6p22 (the class I end of the MHC) also excluded
ex = pd.read_csv(RES / "altloci_genes_e76.tsv", sep="\t", index_col=0)
ex["alt_copy"] = ex.alt_copy.astype(bool)
ex["sub"] = ex.band.fillna("").str.extract(r"^(\d+[pq]\d+(?:\.\d+)?)")[0]
la = ex[ex.lost & ex.alt_copy & ~ex.region_6p21.astype(bool)]
n["e76"]["bands_outside_6p21"] = {k: int(v) for k, v in la["sub"].value_counts().head(3).items()}
o = ex[~ex.band.fillna("").str.match(r"^6p2[12]")]
d = {"alt_lost": int((o.alt_copy & o.lost).sum()), "alt_n": int(o.alt_copy.sum()),
     "other_lost": int((~o.alt_copy & o.lost).sum()), "other_n": int((~o.alt_copy).sum())}
d["frac_alt"], d["frac_other"] = d["alt_lost"] / d["alt_n"], d["other_lost"] / d["other_n"]
d["ratio"] = d["frac_alt"] / d["frac_other"]
n["e76"]["excluding_6p21_6p22"] = test(d)
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
