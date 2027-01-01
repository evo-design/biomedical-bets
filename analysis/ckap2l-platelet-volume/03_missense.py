#!/usr/bin/env python3
"""CKAP2L missense alleles that lower mean platelet volume, against the pooled truncating (pLoF) effect.

Takes the single-variant results of the known common missense allele p.Arg729Cys (rs76036957) and of every other
rare missense allele (allele frequency below 1%, allele count at least 20) whose MPV association reaches P < 1e-6, on
MPV and PDW, and compares them with the pooled per-allele pLoF effects from 02_allelic_series.py.
Writes results/missense.tsv and results/numbers_03.json.
"""
import json
import math

from scipy import stats

from gb_common import RES, aid, dump, load, protein_position, variant_qc, write_tsv

LEAD = "2-112738876-G-A"  # p.Arg729Cys, rs76036957
qc = variant_qc()
va = {c: {v["variant_id"]: v for v in load(f"varassoc_{aid(c)}.json")} for c in ("30100", "30110")}
n2 = json.loads((RES / "numbers_02.json").read_text())


def se(v):
    return abs(v["BETA"]) / stats.norm.isf(v["Pvalue"] / 2)


sel = [LEAD] + sorted(
    vid for vid, v in va["30100"].items()
    if qc[vid]["consequence"] == "missense_variant" and v["AF"] < 0.01 and v["AC"] >= 20 and v["Pvalue"] < 1e-6
    and vid != LEAD)
rows, num = [], {}
for vid in sel:
    q = qc[vid]
    r = dict(variant_id=vid, hgvsp=q["hgvsp"], aa=protein_position(dict(hgvsp=q["hgvsp"], hgvsc=q["hgvsc"],
                                                                       variant_id=vid)),
             rsid=q.get("rsid") or "", ac=va["30100"][vid]["AC"], af=va["30100"][vid]["AF"])
    for c, t in (("30100", "mpv"), ("30110", "pdw")):
        v = va[c][vid]
        r[f"{t}_beta"], r[f"{t}_p"], r[f"{t}_se"] = v["BETA"], v["Pvalue"], se(v)
    rows.append(r)
    tag = "lead" if vid == LEAD else q["hgvsp"].split("p.")[1]
    for k in ("ac", "af", "aa", "mpv_beta", "mpv_p", "mpv_se", "pdw_beta", "pdw_p", "pdw_se"):
        num[f"missense_{tag}_{k}"] = r[k]
    print(f"{q['hgvsp']} AC {r['ac']:.0f} AF {r['af']:.4%} MPV {r['mpv_beta']:+.3f} (P {r['mpv_p']:.2g}) "
          f"PDW {r['pdw_beta']:+.3f} (P {r['pdw_p']:.2g})")
write_tsv(RES / "missense.tsv", rows, ["variant_id", "hgvsp", "aa", "rsid", "ac", "af", "mpv_beta", "mpv_se", "mpv_p",
                                       "pdw_beta", "pdw_se", "pdw_p"])
lead = rows[0]
for t, c in (("mpv", "30100"), ("pdw", "30110")):
    b, s = n2[f"as_{c}_all_beta"], n2[f"as_{c}_all_se"]
    d = b - lead[f"{t}_beta"]
    sd = math.hypot(s, lead[f"{t}_se"])
    num[f"plof_minus_lead_{t}"] = d
    num[f"plof_minus_lead_{t}_p"] = float(2 * stats.norm.sf(abs(d / sd)))
    num[f"plof_over_lead_{t}"] = b / lead[f"{t}_beta"]
others = rows[1:]
num["n_rare_missense_strong"] = len(others)
num["rare_missense_mpv_min"] = min(r["mpv_beta"] for r in others)
num["rare_missense_mpv_max"] = max(r["mpv_beta"] for r in others)
num["rare_missense_pdw_min"] = min(r["pdw_beta"] for r in others)
num["rare_missense_pdw_max"] = max(r["pdw_beta"] for r in others)
num["rare_missense_ac_total"] = sum(r["ac"] for r in others)
dump("numbers_03.json", num)
print({k: v for k, v in num.items() if k.startswith(("plof", "rare", "n_"))})
