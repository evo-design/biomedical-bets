#!/usr/bin/env python3
"""Cytoplasmic HEp-2 staining and serum globulin in NHANES 1999-2004 and 2011-2012, and the two public tests of the
1999-2004 sera.

Reads the CDC SAS transport files fetched by fetch_data.sh and writes small tables to results/:
  models.tsv         survey-weighted adjusted differences (g/dL) for every contrast shown on the page
  paired.tsv         earlier call x newer call (1999-2004): counts, immunoprecipitation yield, mean globulin
  grade_crosstab.tsv earlier cytoplasm grade x newer cytoplasmic call (1999-2004)
  grades.tsv         weighted mean globulin by cytoplasm grade in each test
  bands.tsv          weighted prevalence of the newer cytoplasmic call by globulin band, each period
  summary.json       counts, rank correlations, Fisher test and the larger of the two period P values of the main
                     contrast (the Bonferroni intersection P is formed in 02_numbers.py with the screen of 01b_screen.py)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from svy import svymean, svyreg  # noqa: E402

DL = DATA / "cytoplasmic-ana-globulin"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

# The 20 immunoprecipitation specificities of the earlier file (tested when its total intensity was 3+ or more).
IP_COLS = ["SSU1RNP", "SSSM", "SSRIBOP", "SSROSSA", "SSLASSB", "SSSUAR2", "SSRPA", "SSJO_1", "SSPL_7", "SSPL_12",
           "SSEJ", "SSOJ", "SSSRP", "SSKU", "SSPM_SCL", "SSMI_2", "SSTOPOI", "SSRNAPOL", "SSU3RNP", "SSNOR_90"]


def rd(name):
    a = pd.read_sas(DL / f"{name}.xpt", format="xport")
    a["SEQN"] = a["SEQN"].astype(int)
    a = a.set_index("SEQN")
    assert a.index.is_unique, name
    num = a.select_dtypes("number").columns
    a[num] = a[num].mask(a[num].abs() < 1e-20, 0.0)  # SAS transport stores 0 as ~5.4e-79
    return a


demo = pd.concat([rd(n) for n in ["DEMO", "DEMO_B", "DEMO_C", "DEMO_G"]])
demo = demo[["RIDAGEYR", "RIAGENDR", "RIDRETH1", "SDMVSTRA", "SDMVPSU", "SDDSRVYR"]]
chem = pd.concat([rd(n)[["LBXSGB", "LBXSTP", "LBXSAL"]] for n in ["LAB18", "L40_B", "L40_C", "BIOPRO_G"]])
new_a, new_g, old = rd("SSANA2_A"), rd("SSANA2_G"), rd("SSANA_A")
assert list(old.columns[-20:]) == IP_COLS


def build(ana, wcol):
    """Participants of an immunofluorescence subsample with a positive weight and a newer-test reading."""
    b = ana.join(demo, how="left").join(chem, how="left")
    b = b[b[wcol].notna() & (b[wcol] > 0) & b["SSMSI"].notna()].copy()
    b["wt"] = b[wcol]
    b["cyt"] = (b.SSCYT > 0).astype(float)
    b["nuc"] = (b.SSNUC > 0).astype(float)
    b["nuc_only"] = ((b.SSNUC > 0) & (b.SSCYT == 0)).astype(float)
    return b


early = build(new_a, "WTANA6YR")
late = build(new_g, "WTANA2YR")
o = old[["SSCYT", "SSTOT"] + IP_COLS].add_prefix("old_")
early = early.join(o, how="left")
assert early.old_SSCYT.notna().all()
early["old_call"] = (early.old_SSCYT >= 3).astype(float)       # earlier convention: intensity 3+ or 4+ is positive
early["old_ge2"] = (early.old_SSCYT >= 2).astype(float)
early["old_grade"] = early.old_SSCYT.astype(float)
ipv = early[["old_" + c for c in IP_COLS]]
early["ip_tested"] = ipv.notna().any(axis=1)
early["ip_hit"] = (ipv == 1).any(axis=1)
assert (early.ip_tested == (early.old_SSTOT >= 3)).all()

rows = []


def add(wave, model, outcome, r):
    rows.append(dict(wave=wave, model=model, outcome=outcome, **r))


summary = {}
for wave, b in [("1999-2004", early), ("2011-2012", late)]:
    allm = pd.Series(True, index=b.index)
    add(wave, "newer cytoplasmic call vs not", "globulin", svyreg(b, allm, "cyt", "LBXSGB"))
    add(wave, "newer cytoplasmic call vs not, no nuclear staining", "globulin", svyreg(b, b.nuc == 0, "cyt", "LBXSGB"))
    add(wave, "newer cytoplasmic call vs not, globulin below 4 g/dL", "globulin",
        svyreg(b, b.LBXSGB < 4, "cyt", "LBXSGB"))
    add(wave, "faint (grade 1) cytoplasmic staining vs none", "globulin", svyreg(b, b.SSCYT <= 1, "cyt", "LBXSGB"))
    add(wave, "nuclear-only staining vs negative (no cytoplasmic staining)", "globulin",
        svyreg(b, b.cyt == 0, "nuc", "LBXSGB"))
    add(wave, "newer cytoplasmic call vs not", "total protein", svyreg(b, allm, "cyt", "LBXSTP"))
    add(wave, "newer cytoplasmic call vs not", "albumin", svyreg(b, allm, "cyt", "LBXSAL"))
    cp = b[b.cyt == 1]
    bb = b.dropna(subset=["LBXSGB"])
    summary[wave] = dict(
        n=int(len(b)), n_cyt=int(b.cyt.sum()), n_cyt_grade1=int((cp.SSCYT == 1).sum()),
        n_cyt_no_nuclear=int((cp.SSNUC == 0).sum()), n_globulin=int(len(bb)),
        cyt_prev_weighted=float(np.average(b.cyt, weights=b.wt)),
        n_cyt_globulin_ge4=int((cp.LBXSGB >= 4).sum()),
        crude_globulin_cyt=float(cp.LBXSGB.mean()), crude_globulin_not=float(b[b.cyt == 0].LBXSGB.mean()),
        spearman_newer_grade=float(stats.spearmanr(bb.SSCYT, bb.LBXSGB).statistic),
    )

# ---------------------------------------------------------------- the earlier test of the same 1999-2004 sera
e = early
allm = pd.Series(True, index=e.index)
add("1999-2004", "earlier cytoplasmic call (3+ or 4+) vs not", "globulin", svyreg(e, allm, "old_call", "LBXSGB"))
add("1999-2004", "earlier cytoplasm grade 2+ or more vs less", "globulin", svyreg(e, allm, "old_ge2", "LBXSGB"))
add("1999-2004", "earlier cytoplasm grade, per grade", "globulin", svyreg(e, allm, "old_grade", "LBXSGB"))
disc = e.old_call != e.cyt
add("1999-2004", "newer-only vs earlier-only call", "globulin", svyreg(e, disc, "cyt", "LBXSGB"))
add("1999-2004", "newer cytoplasmic call vs not, within earlier grade 1 or 2", "globulin",
    svyreg(e, e.old_SSCYT.isin([1, 2]), "cyt", "LBXSGB"))

models = pd.DataFrame(rows)
models.to_csv(OUT / "models.tsv", sep="\t", index=False, float_format="%.10g")

# paired cross-classification
lab = {(0, 0): "neither", (0, 1): "newer only", (1, 0): "earlier only", (1, 1): "both"}
prow = []
for (oc, nc), name in lab.items():
    m = (e.old_call == oc) & (e.cyt == nc)
    g = e[m]
    r = svymean(e, m, "LBXSGB")
    prow.append(dict(group=name, earlier_call=oc, newer_call=nc, n=int(m.sum()), ip_tested=int(g.ip_tested.sum()),
                     ip_hit=int(g.ip_hit.sum()), globulin_mean=r["mean"], globulin_lo=r["lo"], globulin_hi=r["hi"],
                     globulin_n=r["n"]))
paired = pd.DataFrame(prow)
paired.to_csv(OUT / "paired.tsv", sep="\t", index=False, float_format="%.10g")
P = paired.set_index("group")
t = [[P.loc["both", "ip_hit"], P.loc["both", "ip_tested"] - P.loc["both", "ip_hit"]],
     [P.loc["earlier only", "ip_hit"], P.loc["earlier only", "ip_tested"] - P.loc["earlier only", "ip_hit"]]]
fisher = stats.fisher_exact(t)

ct = pd.crosstab(e.old_SSCYT.astype(int), e.cyt.astype(int)).rename(columns={0: "newer_negative", 1: "newer_positive"})
ct.index.name = "earlier_grade"
ct.to_csv(OUT / "grade_crosstab.tsv", sep="\t")

# weighted mean globulin by grade in each test (newer grades 2-4 pooled: 32 people)
grows = []
for g in range(5):
    r = svymean(e, e.old_SSCYT == g, "LBXSGB")
    grows.append(dict(test="earlier", grade=str(g), **r))
for g, m in [("0", e.SSCYT == 0), ("1", e.SSCYT == 1), ("2-4", e.SSCYT >= 2)]:
    r = svymean(e, m, "LBXSGB")
    grows.append(dict(test="newer", grade=g, **r))
pd.DataFrame(grows).to_csv(OUT / "grades.tsv", sep="\t", index=False, float_format="%.10g")

# prevalence of the newer cytoplasmic call by globulin band
edges = [0, 2.5, 3.0, 3.5, 4.0, np.inf]
labels = ["<2.5", "2.5-3.0", "3.0-3.5", "3.5-4.0", ">=4.0"]
brows = []
for wave, b in [("1999-2004", early), ("2011-2012", late)]:
    band = pd.cut(b.LBXSGB, edges, right=False, labels=labels)
    for lb in labels:
        m = band == lb
        r = svymean(b, m, "cyt")
        brows.append(dict(wave=wave, band=lb, n=r["n"], n_pos=int(b[m].cyt.sum()), prev=r["mean"], lo=max(r["lo"], 0.0),
                          hi=r["hi"]))
pd.DataFrame(brows).to_csv(OUT / "bands.tsv", sep="\t", index=False, float_format="%.10g")

eg = e.dropna(subset=["LBXSGB"])
p_main = models[models.model == "newer cytoplasmic call vs not"]
p_main = p_main[p_main.outcome == "globulin"].p.tolist()
summary["paired"] = dict(
    n_both_tests=int(len(e)), n_earlier_call=int(e.old_call.sum()), n_newer_call=int(e.cyt.sum()),
    n_both_calls=int(((e.old_call == 1) & (e.cyt == 1)).sum()),
    n_either_call=int(((e.old_call == 1) | (e.cyt == 1)).sum()),
    earlier_grade_nonzero=int((e.old_SSCYT > 0).sum()), newer_grade_nonzero=int((e.SSCYT > 0).sum()),
    newer_pos_earlier_grade1or2=int(((e.cyt == 1) & e.old_SSCYT.isin([1, 2])).sum()),
    newer_pos_earlier_grade0=int(((e.cyt == 1) & (e.old_SSCYT == 0)).sum()),
    ip_tested_total=int(e.ip_tested.sum()), newer_pos_ip_tested=int(e[e.cyt == 1].ip_tested.sum()),
    fisher_or=float(fisher.statistic), fisher_p=float(fisher.pvalue),
    spearman_earlier_grade=float(stats.spearmanr(eg.old_SSCYT, eg.LBXSGB).statistic),
    spearman_newer_grade=float(stats.spearmanr(eg.SSCYT, eg.LBXSGB).statistic),
    spearman_earlier_grade_newer_negative=float(
        stats.spearmanr(eg[eg.cyt == 0].old_SSCYT, eg[eg.cyt == 0].LBXSGB).statistic),
)
# the larger of the two period P values; 02_numbers.py multiplies it by the size of the screen (01b_screen.py)
summary["intersection"] = dict(p_wave_max=float(max(p_main)))
json.dump(summary, open(OUT / "summary.json", "w"), indent=1, sort_keys=True)

pd.set_option("display.width", 220)
print(models.to_string())
print(paired.to_string())
print(ct.to_string())
print(json.dumps(summary, indent=1, sort_keys=True))
