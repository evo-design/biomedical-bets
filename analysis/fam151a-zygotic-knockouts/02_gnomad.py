"""Homozygous predicted loss-of-function carriers of FAM151A in gnomAD v4.1, and whether their number departs from
Hardy-Weinberg expectation once ancestry is taken into account.

    python3 -I analysis/fam151a-zygotic-knockouts/02_gnomad.py

Variants counted: high-confidence LOFTEE calls (lof == "HC") on the MANE Select transcript (ENST00000302250), with no
LOFTEE flags, no variant flags, and passing filters in the call set counted. Pooled expectation = N * p^2 with N = AN/2;
the ancestry-aware expectation sums N_g * p_g^2 over genetic ancestry groups (sex-split rows excluded; the small Amish genome group, ami, is left out), for the main
allele and, summed over variants, for every high-confidence variant together. Pfam domain
boundaries come from InterPro. Writes results/gnomad_plof.tsv, results/gnomad_main_by_group.tsv and results/gnomad.json.
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "fam151a-zygotic-knockouts"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
GROUPS = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "remaining", "sas"]

g = json.loads((DL / "gnomad/FAM151A_gnomad_r4.json").read_text())["data"]["gene"]
mane = g["mane_select_transcript"]["ensembl_id"]
pf = json.loads((DL / "interpro/Q8WW52_pfam.json").read_text())
doms = sorted((f["start"], f["end"]) for r in pf["results"] if r["metadata"]["accession"] == "PF10223"
              for p in r["proteins"] for loc in p["entry_protein_locations"] for f in loc["fragments"])
if len(doms) != 2:
    raise SystemExit(f"ERROR: expected two PF10223 domains, found {doms}")
length = json.loads((DL / "uniprot/Q8WW52.json").read_text())["sequence"]["length"]


def last_codon(v):
    """Last intact codon before the truncation (frameshift or stop), or the codon at the splice site."""
    if v["hgvsp"]:
        m = re.match(r"p\.[A-Z][a-z]{2}(\d+)", v["hgvsp"])
        return int(m.group(1)) - 1
    m = re.match(r"c\.(\d+)", v["hgvsc"])
    return (int(m.group(1)) - 1) // 3 + 1


rows = []
for v in g["variants"]:
    if v["lof"] != "HC" or v["transcript_id"] != mane or v["lof_flags"] or v["flags"]:
        continue
    for cs in ("exome", "genome"):
        c = v[cs]
        if not c or c["filters"]:
            continue
        p = c["ac"] / c["an"]
        pops = {x["id"]: x for x in c["populations"]}
        exp_anc = sum((pops[k]["an"] / 2) * (pops[k]["ac"] / pops[k]["an"]) ** 2 for k in GROUPS if pops[k]["an"])
        rows.append({"variant_id": v["variant_id"], "hgvsc": v["hgvsc"], "hgvsp": v["hgvsp"] or "",
                     "consequence": v["consequence"], "callset": cs, "ac": c["ac"], "an": c["an"], "af": p,
                     "hom": c["homozygote_count"], "hom_exp_pooled": c["an"] / 2 * p * p, "hom_exp_ancestry": exp_anc,
                     "last_codon": last_codon(v)})
V = pd.DataFrame(rows).sort_values(["variant_id", "callset"]).reset_index(drop=True)
V.to_csv(OUT / "gnomad_plof.tsv", sep="\t", index=False, float_format="%.6g")
H = V[V.hom > 0]
alleles = H.groupby(["variant_id", "hgvsc", "hgvsp", "last_codon"]).hom.sum().reset_index().sort_values("hom", ascending=False)
# per allele and call set: observed and within-ancestry expected homozygotes (0 where a call set does not carry the
# variant or fails filters)
VA = V.set_index(["variant_id", "callset"])
def _cell(vid, cs, col):
    return float(VA.loc[(vid, cs), col]) if (vid, cs) in VA.index else 0.0
main = alleles.iloc[0]
M = V[V.variant_id == main.variant_id].set_index("callset")
in_d1 = alleles[(alleles.last_codon >= doms[0][0]) & (alleles.last_codon < doms[0][1])]

# main allele by ancestry group
grp = []
v = [x for x in g["variants"] if x["variant_id"] == main.variant_id and x["transcript_id"] == mane][0]
for cs in ("exome", "genome"):
    pops = {x["id"]: x for x in v[cs]["populations"]}
    for k in GROUPS:
        x = pops[k]
        if not x["an"]:
            continue
        p = x["ac"] / x["an"]
        grp.append({"callset": cs, "group": k, "ac": x["ac"], "an": x["an"], "af": p, "hom": x["homozygote_count"],
                    "hom_exp": x["an"] / 2 * p * p, "hom_freq": x["homozygote_count"] / (x["an"] / 2)})
G = pd.DataFrame(grp)
G.to_csv(OUT / "gnomad_main_by_group.tsv", sep="\t", index=False, float_format="%.6g")

res = {
    "mane": mane, "length": length, "pfam_domains": doms,
    "n_hc_variants": int(V.variant_id.nunique()),
    "hom_total": int(V.hom.sum()), "hom_exome": int(V[V.callset == "exome"].hom.sum()),
    "hom_genome": int(V[V.callset == "genome"].hom.sum()), "n_alleles_with_hom": int(len(alleles)),
    "alleles": [{"variant_id": r.variant_id, "hgvsc": r.hgvsc, "hgvsp": r.hgvsp, "last_codon": int(r.last_codon),
                 "hom": int(r.hom),
                 **{f"{k}_{cs}": _cell(r.variant_id, cs, c) for cs in ("exome", "genome")
                    for k, c in (("hom", "hom"), ("hom_exp_ancestry", "hom_exp_ancestry"))},
                 "hom_exp_ancestry": _cell(r.variant_id, "exome", "hom_exp_ancestry")
                 + _cell(r.variant_id, "genome", "hom_exp_ancestry")} for r in alleles.itertuples()],
    "hom_other_alleles": int(alleles.hom.sum() - main.hom),
    "hom_truncating_in_domain1": int(in_d1.hom.sum()), "n_alleles_in_domain1": int(len(in_d1)),
    "main": {"variant_id": main.variant_id, "hgvsc": main.hgvsc, "hgvsp": main.hgvsp, "last_codon": int(main.last_codon),
             **{f"{k}_{cs}": float(M.loc[cs, k]) for cs in ("exome", "genome")
                for k in ("ac", "an", "af", "hom", "hom_exp_pooled", "hom_exp_ancestry")}},
}
m = res["main"]
for cs in ("exome", "genome"):
    m[f"ratio_pooled_{cs}"] = m[f"hom_{cs}"] / m[f"hom_exp_pooled_{cs}"]
    m[f"ratio_ancestry_{cs}"] = m[f"hom_{cs}"] / m[f"hom_exp_ancestry_{cs}"]
    m[f"n_people_{cs}"] = m[f"an_{cs}"] / 2
m["hom_total"] = m["hom_exome"] + m["hom_genome"]
# every high-confidence variant together: homozygotes for the same allele against the within-ancestry expectation
# summed over variants (compound heterozygotes are not released by gnomAD)
av = {}
for cs in ("exome", "genome"):
    s = V[V.callset == cs]
    av[f"hom_{cs}"] = int(s.hom.sum())
    av[f"hom_exp_ancestry_{cs}"] = float(s.hom_exp_ancestry.sum())
    av[f"ratio_ancestry_{cs}"] = av[f"hom_{cs}"] / av[f"hom_exp_ancestry_{cs}"]
av["hom_total"] = int(V.hom.sum())
av["hom_exp_ancestry_total"] = float(V.hom_exp_ancestry.sum())
av["ratio_ancestry_total"] = av["hom_total"] / av["hom_exp_ancestry_total"]
o = V[V.variant_id != main.variant_id]
av["other_variants_n"] = int(o.variant_id.nunique())
av["other_variants_hom"] = int(o.hom.sum())
av["other_variants_hom_exp_ancestry"] = float(o.hom_exp_ancestry.sum())
res["all_variants"] = av
gi = G.set_index(["callset", "group"])
res["by_group"] = {f"{cs}|{k}": {c: float(gi.loc[(cs, k), c]) for c in ("af", "hom", "hom_exp", "hom_freq", "an")}
                   for cs, k in gi.index}
res["max_group_hom_freq"] = {k: float(G.loc[G.hom_freq.idxmax(), k]) if k != "callset" and k != "group" else
                             G.loc[G.hom_freq.idxmax(), k] for k in ("callset", "group", "hom", "hom_freq", "an")}
res["max_group_hom_freq"]["people"] = res["max_group_hom_freq"]["an"] / 2
json.dump(res, open(OUT / "gnomad.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: res[k] for k in res if k != "by_group"}, indent=1))
print(G.to_string())
