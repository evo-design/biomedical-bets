#!/usr/bin/env python3
"""Step 3: where the truncations sit, and how large common-variant effects at the locus are.

1. Last exon. SLFN14 ends in a long final exon (codons 636 to 912 of the canonical transcript), where a premature stop
   is expected to escape nonsense-mediated decay and leave a truncated protein. Truncating variants of the burden test
   are split by exon (last vs earlier) and pooled separately for PDW, MPV and reticulocyte percentage, and the
   last-exon pool is refitted without p.Tyr828Ter, its most carried variant.
2. Single alleles quoted on the page: p.Tyr828Ter (the commonest last-exon stop) and c.2556dup (p.Thr853fs).
3. A second leave-out: the pooled effect of variants seen at least three times, without the variant with the smallest
   P value.
4. Linkage ceiling: the largest per-allele effect among common, genome-wide significant variants within 1 Mb in
   Pan-UK Biobank (European ancestry), divided by the pooled truncating effect.
5. Common missense variants of SLFN14 (allele frequency 1% to 99%) in the Genebass single-variant results.

Writes results/exon_split.tsv, results/ld_ceiling.tsv, results/ld_region_30110.tsv, results/gene_grch37.json,
results/common_missense.tsv and results/numbers_03.json.
"""
import json

import config as C
from gb_common import DL, RES, aid, allelic_series, dump, ivw, ld_ceiling, load, variant_qc, variant_table, write_tsv

num = {}
cds = json.loads((DL / "ensembl_canonical_cds.json").read_text())["seq"]
num["canonical_protein_length"] = len(cds) // 3 - 1

tx = json.loads((DL / "ensembl_canonical_transcript.json").read_text())
if tx["strand"] != -1:
    raise RuntimeError("SLFN14 is expected on the minus strand")
exons = sorted(tx["Exon"], key=lambda e: -e["start"])          # transcript order on the minus strand
tl_start, tl_end = tx["Translation"]["end"], tx["Translation"]["start"]   # first and last coding base (GRCh38)
last = exons[-1]
if not last["start"] <= tl_end <= last["end"]:
    raise RuntimeError("translation does not end in the last exon")
# coding bases upstream of the last exon -> first full codon encoded by the last exon
coding_before = 0
for e in exons[:-1]:
    lo, hi = max(e["start"], tl_end), min(e["end"], tl_start)
    if hi >= lo:
        coding_before += hi - lo + 1
num["last_exon_first_codon"] = coding_before // 3 + 1 + (1 if coding_before % 3 else 0)
num["last_exon_coding_bases"] = (last["end"] - tl_end + 1)
num["n_exons"] = len(exons)

split = []
for code in C.VARIANT_TRAITS:
    rows, _, _ = variant_table(code)
    rows = [r for r in rows if r["usable"]]
    sign = -1 if code in ("30110", "30100") else 1
    in_last = [r for r in rows if last["start"] <= r["pos"] <= last["end"]]
    earlier = [r for r in rows if not last["start"] <= r["pos"] <= last["end"]]
    for name, sub in (("lastexon", in_last), ("earlier", earlier)):
        w = ivw(sub)
        for k in ("beta", "se", "z", "p", "n", "ac"):
            num[f"{name}_{code}_{k}"] = w[k]
        split.append(dict(field=code, part=name, n=w["n"], ac=w["ac"], beta=w["beta"], se=w["se"], p=w["p"]))
    num[f"lastexon_{code}_n_same"] = sum(1 for r in in_last if r["beta"] * sign > 0)
    # leave-out within the last exon: the pool without p.Tyr828Ter, its most carried variant
    w = ivw([r for r in in_last if not (r["hgvsp"] or "").endswith("p.Tyr828Ter")])
    if w["n"] != len(in_last) - 1:
        raise RuntimeError("expected exactly one p.Tyr828Ter row in the last exon")
    for k in ("beta", "se", "z", "p", "n", "ac"):
        num[f"lastexon_drop_tyr828_{code}_{k}"] = w[k]
    for r in rows:
        hg = r["hgvsp"] or ""
        if hg.endswith("p.Tyr828Ter"):
            num[f"tyr828_{code}_beta"], num[f"tyr828_{code}_p"], num[f"tyr828_{code}_ac"] = r["beta"], r["p"], r["ac"]
            num[f"tyr828_{code}_se"] = r["se"]
        if r["hgvsc"].endswith("c.2556dup"):
            num[f"thr853fs_{code}_beta"], num[f"thr853fs_{code}_p"], num[f"thr853fs_{code}_ac"] = r["beta"], r["p"], r["ac"]
    # leave-out within the variants seen at least three times
    ac3 = [r for r in rows if r["ac"] >= 3]
    top = min(ac3, key=lambda r: r["p"])
    w = ivw([r for r in ac3 if r is not top])
    for k in ("beta", "se", "z", "p", "n"):
        num[f"ac3_drop_strongest_{code}_{k}"] = w[k]
    num[f"ac3_drop_strongest_{code}_p_one_sided"] = w["p"] / 2
    print(f"{code}: last exon {num[f'lastexon_{code}_n']} variants AC {num[f'lastexon_{code}_ac']:.0f} "
          f"beta {num[f'lastexon_{code}_beta']:+.3f} P {num[f'lastexon_{code}_p']:.2g}; earlier "
          f"{num[f'earlier_{code}_n']} beta {num[f'earlier_{code}_beta']:+.3f} P {num[f'earlier_{code}_p']:.2g}; "
          f"AC>=3 without {top['hgvsp'].split(':')[-1]} {w['beta']:+.3f} z {w['z']:+.2f} P {w['p']:.2g}")
write_tsv(RES / "exon_split.tsv", split, ["field", "part", "n", "ac", "beta", "se", "p"])

lc = []
for code in C.PANUKB_TRAITS:
    pa = num.get(f"as_{code}_all_beta") or json.loads((RES / "numbers_02.json").read_text())[f"as_{code}_all_beta"]
    d = ld_ceiling(code, pa)
    for k, v in d.items():
        num[f"ld_{code}_{k}"] = v
    lc.append(dict(field=code, plof_per_allele=pa, **d))
    print(f"ceiling {code}: {d['n_common_sig']} common significant of {d['n_rows']}; max |beta| {d['max_abs_beta']:.4f} "
          f"(AF {d['top_af']:.4f}, pos37 {d['top_pos37']}) ratio {d['ratio']:.2f}")
write_tsv(RES / "ld_ceiling.tsv", lc, ["field", "plof_per_allele", "n_rows", "n_common_sig", "max_abs_beta", "top_pos37",
                                       "top_af", "top_beta", "top_p", "ratio"])

# Fig. 1E inputs, written here so that the figure step reads results/ only: the PDW variants that pass the ceiling's
# filter (common, genome-wide significant, high confidence, within 1 Mb), as given, and the gene's GRCh37 span
import math  # noqa: E402
import pandas as pd  # noqa: E402
reg = pd.read_csv(DL / "panukb_30110_region.tsv.gz", sep="\t", dtype=str)
v = {c: pd.to_numeric(reg[c], errors="coerce") for c in ("pos", "af_EUR", "beta_EUR", "neglog10_pval_EUR")}
keep = ((v["af_EUR"] >= 0.01) & (v["af_EUR"] <= 0.99) & (v["neglog10_pval_EUR"] > -math.log10(5e-8))
        & (reg["low_confidence_EUR"].str.lower() != "true"))
reg.loc[keep, ["pos", "af_EUR", "beta_EUR", "neglog10_pval_EUR"]].to_csv(RES / "ld_region_30110.tsv", sep="\t",
                                                                          index=False)
g37 = json.loads((DL / "ensembl_grch37_gene.json").read_text())
(RES / "gene_grch37.json").write_text(json.dumps({k: g37[k] for k in ("seq_region_name", "start", "end")}) + "\n")

qc = variant_qc()
cm = {}
for code in C.VARIANT_TRAITS:
    for x in load(f"varassoc_{aid(code)}.json"):
        q = qc.get(x["variant_id"])
        if q is None or q["consequence"] != "missense_variant" or not 0.01 <= float(x["AF"]) <= 0.99:
            continue
        r = cm.setdefault(x["variant_id"], dict(variant_id=x["variant_id"], hgvsp=q["hgvsp"].split(":")[-1],
                                                rsid=q.get("rsid") or "", af=float(x["AF"])))
        r[f"beta_{code}"], r[f"p_{code}"] = float(x["BETA"]), float(x["Pvalue"])
cm = sorted(cm.values(), key=lambda r: -r["af"])
if not cm:
    raise RuntimeError("no common missense variants found")
write_tsv(RES / "common_missense.tsv", cm,
          ["variant_id", "hgvsp", "rsid", "af"] + [f"{s}_{c}" for c in C.VARIANT_TRAITS for s in ("beta", "p")])
num["cm_n"] = len(cm)
num["cm_n_lower_pdw_sig"] = sum(1 for r in cm if r["beta_30110"] < 0 and r["p_30110"] < 5e-8)
for r in cm:
    if r["hgvsp"] == "p.Gln93Arg":
        for c in C.VARIANT_TRAITS:
            num[f"q93r_{c}_beta"], num[f"q93r_{c}_p"] = r[f"beta_{c}"], r[f"p_{c}"]
        num["q93r_af"] = r["af"]
    print(f"  {r['hgvsp']:>16} {r['rsid']:>12} AF {r['af']:.4f} PDW {r['beta_30110']:+.3f} ({r['p_30110']:.1e}) "
          f"MPV {r['beta_30100']:+.3f} retic {r['beta_30240']:+.3f}")
dump("numbers_03.json", num)
