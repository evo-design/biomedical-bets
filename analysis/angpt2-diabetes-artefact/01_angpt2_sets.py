"""Step 1: the Open Targets credible sets of the UK Biobank Olink ANGPT2 study.

Writes
  results/angpt2_credible_sets.tsv   all credible sets: lead, effect, P, cis/trans flag, distance to the ANGPT2 TSS
  results/ppp1r3b_set_members.tsv    members of the set led by rs4841133, with log Bayes factors
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import LEAD, RES, gene_tss, ot_json, write_tsv  # noqa: E402

d = ot_json("angpt2_study_credible_sets.json")
st = d["study"]
chrom, tss, gstart, gend, strand = gene_tss("ANGPT2")
loc = st["target"]["genomicLocation"]
if (loc["chromosome"], loc["start"], loc["end"]) != (chrom, gstart, gend):
    raise RuntimeError(f"ANGPT2 coordinates differ between Open Targets {loc} and Ensembl {(chrom, gstart, gend)}")
rows, members = [], []
for r in st["credibleSets"]["rows"]:
    vid = r["variant"]["id"]
    c, pos = vid.split("_")[0], int(vid.split("_")[1])
    p = r["pValueMantissa"] * 10.0 ** r["pValueExponent"]
    rows.append({"studyLocusId": r["studyLocusId"], "lead": vid, "rsid": ";".join(r["variant"]["rsIds"]),
                 "chrom": c, "pos": pos, "beta_alt": r["beta"], "p": p,
                 "mlog10p": -(math.log10(r["pValueMantissa"]) + r["pValueExponent"]),
                 "isTransQtl": r["isTransQtl"], "finemapping": r["finemappingMethod"],
                 "dist_to_tss_mb": abs(pos - tss) / 1e6 if c == chrom else float("nan"),
                 "n_members": r["locus"]["count"]})
    if vid == LEAD:
        for m in r["locus"]["rows"]:
            members.append({"variant": m["variant"]["id"], "rsid": ";".join(m["variant"]["rsIds"] or []),
                            "logBF": m["logBF"], "posterior_probability": m["posteriorProbability"],
                            "beta_alt": m["beta"]})
sets = pd.DataFrame(rows).sort_values(["chrom", "pos"], key=lambda s: s.map(lambda x: int(x)) if s.name in ("chrom", "pos") else s)
sets = sets.reset_index(drop=True)
if len(sets) != st["credibleSets"]["count"]:
    raise RuntimeError("credible-set page incomplete")
if not members:
    raise RuntimeError("no members for the rs4841133 set")
sets["study_n"] = st["nSamples"]
sets["ot_release"] = f"{d['meta']['dataVersion']['year']}.{d['meta']['dataVersion']['month']}"
write_tsv(sets, RES / "angpt2_credible_sets.tsv")
write_tsv(pd.DataFrame(members).sort_values("logBF", ascending=False), RES / "ppp1r3b_set_members.tsv")
print(sets[["lead", "rsid", "beta_alt", "mlog10p", "isTransQtl", "dist_to_tss_mb"]].to_string())
