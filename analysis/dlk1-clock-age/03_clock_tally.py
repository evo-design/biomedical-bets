#!/usr/bin/env python3
"""Step 3: clock weight sign against genetic direction for the proteins of the Lehallier et al. 2019 proteomic clock.

Rules
  - Clock aptamer: nonzero weight in the 373-protein clock (Lehallier ST7, full model).
  - Instrument: the top cis credible set (largest log Bayes factor) of the same aptamer in INTERVAL SomaScan (Sun et al.
    2018; Open Targets 26.12), matched by SomaScan SeqId; lead beta per effect (alternate) allele.
  - Per-allele clock shift (years) = clock weight x lead beta (clock inputs are z-scaled log10 RFU, so a beta in SD
    units converts directly).
  - Genetic direction, two sources:
      (a) colocalization of that credible set with a FinnGen R12 endpoint of an age-related disease (pattern RX below;
          h4 >= 0.8, beta-ratio sign +1 or -1; the sum of signs if several);
      (c) Mendelian randomization on parental lifespan (Timmers et al. 2019; beta1 = log hazard protection ratio,
          positive = longer life): Wald ratio at the lead lifted to GRCh37 (UCSC chain), matched on alleles (strand
          flips allowed; palindromic leads with allele frequency 0.4 to 0.6 dropped). When the lead is absent, the
          credible-set variant with the highest posterior probability present in Timmers is used, with its own beta.
          Counted when P < 0.05.
  - Call: protective but older (pbo) when clock weight x disease sign < 0 or clock weight x lifespan effect > 0;
    concordant (conc) when the reverse; mixed when sources disagree.
Writes results/clock_tally.tsv (all clock aptamers with an instrument) and results/clock_tally.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "dlk1-clock-age" / "dl"
WORK = DATA / "dlk1-clock-age" / "work"
RX = re.compile(r"^(I9_|C3_|G6_AD|G6_DEMENTIA|F5_DEMENTIA|G6_PARKINSON|T2D|E4_DM2|N14_CHRONKIDNEYDIS|N14_RENFAIL|J10_COPD|"
                r"M13_OSTEOPOROSIS|M13_ARTHROSIS|H7_AMD|H7_CATARACT|H7_GLAUCOMA|K11_CIRRHOSIS|CIRRHOSIS|C_STROKE|"
                r"AUD_SWEDISH|G6_ALS|COPD)")
OUT = {}

# ---------------------------------------------------------------- Lehallier 2019: ST1 names, ST4 age model, ST7 clock
xl = pd.ExcelFile(DL / "lehallier2019" / "41591_2019_673_MOESM3_ESM.xlsx")
names = {s.split(" ")[0]: s for s in xl.sheet_names}


def sheet(code):
    d = xl.parse(names[code], header=2)
    return d.loc[:, [c for c in d.columns if not str(c).startswith("Unnamed")]]


st7 = sheet("ST7").rename(columns={"Variable": "ID", "Coefficients full model (373 proteins)": "clock_coef"})[["ID", "clock_coef"]]
leh = sheet("ST1").dropna(subset=["ID"]).merge(sheet("ST4")[["ID", "q.Age", "Coefficient.Age"]], on="ID", how="left") \
    .merge(st7, on="ID", how="left")
leh["seq"] = leh.ID.str.split(".").str[1] + "-" + leh.ID.str.split(".").str[2]
clk = leh[leh.clock_coef.fillna(0) != 0].copy()
OUT["n_clock_aptamers"] = int(len(clk))
print("clock aptamers:", len(clk))

# ---------------------------------------------------------------- SomaScan instruments (step 1)
top = pd.read_csv(WORK / "sun_top_cis.tsv", sep="\t")
parts = top.traitFromSource.str.split(".")
top["seq"] = parts.str[1] + "-" + parts.str[2]
d = clk.merge(top[["studyId", "seq", "credibleSetId", "leadVariantId", "reportedBeta", "reportedStandardError"]], on="seq")
d = d.rename(columns={"reportedBeta": "beta", "reportedStandardError": "se"})
OUT["n_instrumented"] = int(len(d))
# genes counted by symbol; one aptamer (APOE.5312.49.3) has a blank symbol, so the ID prefix stands in for it
d["gene_symbol"] = d.EntrezGeneSymbol.fillna(d.ID.str.split(".").str[0])
OUT["n_instrumented_genes"] = int(d.gene_symbol.nunique())
d["shift"] = d.clock_coef * d.beta
print("clock aptamers with a same-aptamer SomaScan cis instrument:", len(d), "genes", d.gene_symbol.nunique())

# (a) FinnGen colocalization
co = pd.read_csv(WORK / "sun_top_coloc.tsv", sep="\t")
co = co[co.rightLocusId.isin(d.credibleSetId)].copy()
co["code"] = co.leftStudyId.str.replace("FINNGEN_R12_", "", regex=False)
co = co[co.code.str.match(RX) & (co.h4 >= 0.8) & (co.betaRatioSignAverage.abs() == 1)]
d["s_dis"] = d.credibleSetId.map(co.groupby("rightLocusId").betaRatioSignAverage.agg(lambda x: np.sign(x.sum())))
d["codes"] = d.credibleSetId.map(co.groupby("rightLocusId").code.agg(lambda x: ";".join(sorted(set(x)))))

# (c) parental lifespan
lifted = pd.read_csv(WORK / "lifted.tsv", sep="\t", dtype={"chr37": str}).set_index("variantId")
tm = pd.read_csv(WORK / "timmers_rows.tsv", sep="\t", dtype={"chr": str})
tm_by = {k: g for k, g in tm.groupby(["chr", "pos"])}
var = pd.read_csv(WORK / "sun_top_variants.tsv", sep="\t")
COMP = str.maketrans("ACGT", "TGCA")


def lookup(variant, mid_palindrome_drop=True):
    """Timmers effect (protection, per alternate allele) at a GRCh38 variant, or None."""
    if variant not in lifted.index or pd.isna(lifted.at[variant, "pos37"]):
        return None, "unlifted"
    ref, alt = variant.split("_")[2], variant.split("_")[3]
    g = tm_by.get((str(lifted.at[variant, "chr37"]), int(lifted.at[variant, "pos37"])))
    if g is None:
        return None, "absent"
    for t in g.itertuples():
        if {t.a1, t.a0} == {ref, alt}:
            if {ref, alt} in ({"A", "T"}, {"C", "G"}) and 0.4 <= t.freq1 <= 0.6:
                return None, "palindromic_mid"
            return ((1 if t.a1 == alt else -1) * t.beta1, t.se, t.p), "ok"
        if {t.a1.translate(COMP), t.a0.translate(COMP)} == {ref, alt}:
            return ((1 if t.a1.translate(COMP) == alt else -1) * t.beta1, t.se, t.p), "flip"
    return None, "absent"


bout, seout, mstat, bexp = [], [], [], []
for r in d.itertuples():
    hit, s = lookup(r.leadVariantId)
    used_beta = r.beta
    if hit is None and s in ("absent", "unlifted"):
        cand = var[(var.credibleSetId == r.credibleSetId)].sort_values("posteriorProbability", ascending=False)
        for c in cand.itertuples():
            h2, s2 = lookup(c.variantId)
            if h2 is not None and s2 == "ok":
                hit, s, used_beta = h2, "fallback", c.reportedBeta
                break
    bout.append(hit[0] if hit else np.nan)
    seout.append(hit[1] if hit else np.nan)
    mstat.append(s)
    bexp.append(used_beta)
d["b_out"], d["se_out"], d["match"], d["b_exp_used"] = bout, seout, mstat, bexp
d["b_mr"] = d.b_out / d.b_exp_used
d["se_mr"] = d.se_out / d.b_exp_used.abs()
d["p_mr"] = 2 * stats.norm.sf(np.abs(d.b_mr / d.se_mr))
OUT["timmers_match"] = {k: int(v) for k, v in d.match.value_counts().items()}
print("Timmers match:", OUT["timmers_match"])


def call(r):
    ev = []
    if pd.notna(r.s_dis) and r.s_dis != 0:
        ev.append(("disease", "pbo" if r.clock_coef * r.s_dis < 0 else "conc"))
    if pd.notna(r.p_mr) and r.p_mr < 0.05:
        ev.append(("lifespan", "pbo" if r.clock_coef * r.b_mr > 0 else "conc"))
    c = {x[1] for x in ev}
    return pd.Series({"call": "pbo" if c == {"pbo"} else "conc" if c == {"conc"} else ("mixed" if c else ""),
                      "source": "+".join(x[0] for x in ev)})


d = pd.concat([d, d.apply(call, axis=1)], axis=1)
ev = d[d.call.isin(["pbo", "conc"])]
n1, n2 = int((ev.call == "pbo").sum()), int((ev.call == "conc").sum())
OUT["calls"] = {"pbo": n1, "conc": n2, "mixed": int((d.call == "mixed").sum()), "n": n1 + n2,
                "binom_p": float(stats.binomtest(n1, n1 + n2).pvalue)}
OUT["lifespan_only_calls"] = int((ev.source == "lifespan").sum())
dis = ev[ev.source.str.contains("disease")]
OUT["disease_supported"] = {"pbo": int((dis.call == "pbo").sum()), "conc": int((dis.call == "conc").sum())}
OUT["lifespan_p05"] = {"n": int((d.p_mr < 0.05).sum()), "tested": int(d.p_mr.notna().sum())}
named = {}
for g in ["DLK1", "RET", "CHRDL2"]:
    r = d[d.EntrezGeneSymbol == g].iloc[0]
    named[g] = {"aptamer": r.ID, "clock_coef": float(r.clock_coef), "lead": r.leadVariantId, "beta": float(r.beta),
                "shift": float(r["shift"]), "b_mr": float(r.b_mr), "p_mr": float(r.p_mr), "call": r.call,
                "source": r.source, "codes": None if pd.isna(r.codes) else r.codes}
OUT["named"] = named
cols = ["EntrezGeneSymbol", "ID", "clock_coef", "q.Age", "Coefficient.Age", "credibleSetId", "leadVariantId", "beta", "se",
        "shift", "s_dis", "codes", "match", "b_exp_used", "b_out", "se_out", "b_mr", "se_mr", "p_mr", "call", "source"]
d[cols].sort_values("ID").to_csv(RES / "clock_tally.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(OUT, open(RES / "clock_tally.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: OUT[k] for k in ["n_clock_aptamers", "n_instrumented", "n_instrumented_genes", "calls",
                                      "lifespan_only_calls", "disease_supported", "lifespan_p05"]}))
print(ev[["EntrezGeneSymbol", "ID", "clock_coef", "shift", "s_dis", "codes", "b_mr", "p_mr", "call", "source"]]
      .sort_values("shift", key=abs, ascending=False).to_string())
print(json.dumps(named, indent=1))
