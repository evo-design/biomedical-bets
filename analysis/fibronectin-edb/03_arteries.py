#!/usr/bin/env python3
"""Exploratory: is the high EDB RNA amount in GTEx arteries explained by atherosclerosis noted by the GTEx pathologist?

Artery samples are split by their pathology notes (SMPTHNTS): plaque noted if the notes match atheroscl, plaque or
atheroma and do not negate it ("no plaque", "no atherosclerosis", "no intimal, luminal, or significant plaque", "free of
plaque"); otherwise no plaque noted. The excess is read as not explained by noted plaque if aorta without noted
plaque stays at least 2-fold above the lead-tumor median. Mann-Whitney U test of EDB RPM, plaque noted against not noted, within each artery.
Inputs: results/sample_shares.tsv.gz, results/n02.json, the Snaptron GTEx sample table (pathology notes).
Outputs: results/artery_plaque.tsv, results/n03.json
"""
from scipy import stats
from common import *

n02 = json.load(open(RES / "n02.json"))
LEAD_RPM = n02["lead"]["median_rpm"]
S = pd.read_csv(RES / "sample_shares.tsv.gz", sep="\t", low_memory=False)
S = S[(S.source == "GTEx") & S.group.isin(ARTERIES)]
notes = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", low_memory=False, usecols=["rail_id", "SMPTHNTS"])
d = S.merge(notes, on="rail_id", how="left")
if d.SMPTHNTS.isna().all():
    raise SystemExit("no pathology notes joined")
t = d.SMPTHNTS.fillna("").str.lower()
pos = t.str.contains(r"atheroscl|plaque|atheroma") & ~t.str.contains(
    r"\bno (?:significant |intimal |luminal )?(?:plaque|atheroscl)|free of plaque")
d["group_plaque"] = np.where(pos, "plaque noted", "no plaque noted")
rows, N = [], {"lead_rpm": LEAD_RPM, "n_missing_notes": int(d.SMPTHNTS.isna().sum())}
for tis, g in d.groupby("group"):
    for grp, h in g.groupby("group_plaque"):
        rows.append({"tissue": tis, "group": grp, "n": len(h), "median_rpm": float(h.rpm.median()),
                     "fold_vs_lead": float(h.rpm.median() / LEAD_RPM), "median_share": float(h.share.median()),
                     "n_share_inf": int(h.share.notna().sum())})
    x, y = g[g.group_plaque == "plaque noted"].rpm, g[g.group_plaque == "no plaque noted"].rpm
    p = float(stats.mannwhitneyu(x, y).pvalue)
    N[tis] = {"mwu_p": p, "n": int(len(g))}
R = pd.DataFrame(rows).sort_values(["tissue", "group"]).reset_index(drop=True)
R.to_csv(RES / "artery_plaque.tsv", sep="\t", index=False, float_format="%.6g")
for r in R.to_dict("records"):
    N[r["tissue"]][r["group"]] = {k: r[k] for k in ("n", "median_rpm", "fold_vs_lead", "median_share")}
dump(N, RES / "n03.json")
print(R.to_string())
print(json.dumps(N, indent=1))
