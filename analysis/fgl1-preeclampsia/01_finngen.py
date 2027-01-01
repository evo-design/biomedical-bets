"""The FGL1 frameshift in FinnGen R12: pre-eclampsia association, the region around it, fine-mapping, and the
phenome-wide pattern of the frameshift and of the published FGL1 missense lead.

    python3 -I analysis/fgl1-preeclampsia/01_finngen.py

Inputs (GRCh38): FinnGen R12 pre-eclampsia (O15_PREECLAMPS) summary statistics within 1 Mb of the frameshift, rows
for the two FGL1 variants in seven more endpoints, the endpoint manifest, the SuSiE credible-set summary and credible-set variants, PheWeb R12 phenome-wide results for the
two FGL1 variants, and Ensembl 1000 Genomes Finnish LD with the frameshift (for coloring the regional plot).
Writes results/finngen.json, results/region_O15_PREECLAMPS.tsv, results/susie_fgl1_cs.tsv,
results/pregnancy_endpoints.tsv and results/pheweb_frameshift_all.tsv.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "fgl1-preeclampsia"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(exist_ok=True)
FS_POS, MS_POS = 17868961, 17868560          # rs201941547 (A>AT, frameshift), rs2653414 (C>A, p.Trp256Leu)
EP = "O15_PREECLAMPS"
Z = 1.959963984540054
# Pregnancy endpoints shown in the figure, and essential hypertension outside pregnancy as a contrast.
PREG = ["O15_PREECLAMPS", "O15_PRE_OR_ECLAMPSIA", "O15_HYPTENSPREG", "O15_PREEC_OR_FETGRO", "O15_GESTAT_HYPERT",
        "O15_GESTAT_OEDEM_PREINUR"]
CONTRAST = ["I9_HYPTENS", "I9_HYPTENSESS"]


def ci(beta, se):
    return [math.exp(beta - Z * se), math.exp(beta + Z * se)]


man = pd.read_csv(DL / "finngen_r12/finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
R = pd.read_csv(DL / f"finngen_r12/region_{EP}.tsv", sep="\t").rename(columns={"#chrom": "chrom"})
if R.empty:
    raise SystemExit("ERROR: empty FinnGen region file")
R = R.sort_values(["pos", "ref", "alt"]).reset_index(drop=True)

# LD with the frameshift (1000 Genomes phase 3 FIN; Ensembl reports pairs with r2 >= 0.05)
ld = json.loads((DL / "ensembl_ld/window_rs201941547_FIN.json").read_text())
if not ld:
    raise SystemExit("ERROR: empty Ensembl LD window for rs201941547")
r2 = {}
for x in ld:
    other = x["variation2"] if x["variation1"] == "rs201941547" else x["variation1"]
    r2[other] = max(r2.get(other, 0.0), float(x["r2"]))
# a row can carry several rsIDs; take the largest r2 among those Ensembl reports (NaN if none is reported)
R["r2_frameshift"] = [max([r2[s] for s in str(rs).split(",") if s in r2], default=float("nan")) for rs in R.rsids]
R.loc[R.pos == FS_POS, "r2_frameshift"] = 1.0
R[["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases",
   "af_alt_controls", "r2_frameshift"]].to_csv(OUT / f"region_{EP}.tsv", sep="\t", index=False, float_format="%.6g")


def row(pos, alt):
    s = R[(R.pos == pos) & (R.alt == alt)]
    if len(s) != 1:
        raise SystemExit(f"ERROR: expected one FinnGen row at chr8:{pos} {alt}, found {len(s)}")
    r = s.iloc[0]
    return {"rsid": r.rsids, "ref": r.ref, "alt": r.alt, "p": float(r.pval), "beta": float(r.beta), "se": float(r.sebeta),
            "OR": math.exp(r.beta), "OR_ci": ci(r.beta, r.sebeta), "af": float(r.af_alt),
            "af_cases": float(r.af_alt_cases), "af_controls": float(r.af_alt_controls), "nearest_gene": r.nearest_genes}


res = {"endpoint": EP, "cases": int(man.loc[EP, "num_cases"]), "controls": int(man.loc[EP, "num_controls"]),
       "frameshift": row(FS_POS, "AT"), "missense": row(MS_POS, "A")}
res["missense"]["rank_in_region"] = int((R.pval < res["missense"]["p"]).sum() + 1)
res["n_variants_region"] = int(len(R))

win = {}
for w in (250_000, 500_000, 1_000_000):
    s = R[(R.pos - FS_POS).abs() <= w]
    win[str(w)] = {"n": int(len(s)), "n_gws": int((s.pval < 5e-8).sum()), "n_p1e6": int((s.pval < 1e-6).sum())}
res["windows"] = win
top = R.sort_values("pval").head(8)
res["top"] = [{"pos": int(r.pos), "rsid": r.rsids, "gene": r.nearest_genes, "p": float(r.pval), "beta": float(r.beta),
               "af": float(r.af_alt), "r2_frameshift": None if pd.isna(r.r2_frameshift) else float(r.r2_frameshift)}
              for r in top.itertuples()]
res["second"] = res["top"][1]
p1e6 = R[R.pval < 1e-6]
res["p1e6_span"] = {"n": int(len(p1e6)), "start": int(p1e6.pos.min()), "end": int(p1e6.pos.max()),
                    "kb": (int(p1e6.pos.max()) - int(p1e6.pos.min())) / 1000,
                    "min_r2_frameshift": float(p1e6.r2_frameshift.min())}

# SuSiE
cs = pd.read_csv(DL / f"finngen_r12/finngen_R12_{EP}.SUSIE.cred.summary.tsv", sep="\t")
snp = pd.read_csv(DL / f"finngen_r12/finngen_R12_{EP}.SUSIE.snp.filter.tsv", sep="\t")
reg = snp.loc[snp.position == FS_POS, "region"]
if reg.empty:
    raise SystemExit("ERROR: frameshift not in any SuSiE credible set")
reg = reg.iloc[0]
c = cs[cs.region == reg]
if len(c) != 1:
    raise SystemExit(f"ERROR: expected one credible set in {reg}, found {len(c)}")
c = c.iloc[0]
m = snp[(snp.region == reg) & (snp.cs == c.cs)].sort_values("cs_specific_prob", ascending=False)
m["alt"] = m.v.str.split(":").str[3]
m = m.merge(R[["pos", "alt", "rsids"]].rename(columns={"pos": "position"}), on=["position", "alt"], how="left")
if len(m) != int(c.cs_size) or m.rsids.isna().any():
    raise SystemExit("ERROR: credible-set members do not match the summary statistics one to one")
m[["region", "cs", "v", "rsids", "position", "maf", "p", "beta", "cs_specific_prob", "most_severe",
   "gene_most_severe"]].to_csv(OUT / "susie_fgl1_cs.tsv", sep="\t", index=False, float_format="%.6g")
res["susie"] = {"region": reg, "cs_size": int(c.cs_size), "cs_avg_r2": float(c.cs_avg_r2), "cs_min_r2": float(c.cs_min_r2),
                "cs_log10bf": float(c.cs_log10bf), "n_cs_in_region": int((cs.region == reg).sum()),
                "members": [{"rsid": r.rsids, "pos": int(r.position), "pip": float(r.cs_specific_prob),
                             "consequence": r.most_severe, "gene": r.gene_most_severe} for r in m.itertuples()]}
res["susie"]["frameshift_pip"] = float(m.loc[m.position == FS_POS, "cs_specific_prob"].iloc[0])
res["susie"]["pip_fgl1_total"] = float(m.loc[m.gene_most_severe == "FGL1", "cs_specific_prob"].sum())
res["susie"]["pip_pcm1_total"] = float(m.loc[m.gene_most_severe == "PCM1", "cs_specific_prob"].sum())
res["susie"]["n_coding"] = int(m.most_severe.isin(["frameshift_variant", "missense_variant", "stop_gained"]).sum())
res["susie"]["span_kb"] = (int(m.position.max()) - int(m.position.min())) / 1000
ms_pip = snp[(snp.region == reg) & (snp.position == MS_POS)]
res["susie"]["missense_in_filter"] = bool(len(ms_pip))

# PheWeb: phenome-wide results for the two variants
ph = {}
for tag, v in (("frameshift", "8-17868961-A-AT"), ("missense", "8-17868560-C-A")):
    d = json.loads((DL / f"finngen_pheweb/variant_{v}.json").read_text())
    P = pd.DataFrame(d["results"])
    if P.empty:
        raise SystemExit(f"ERROR: no PheWeb results for {v}")
    P = P.sort_values(["pval", "phenocode"]).reset_index(drop=True)
    P["rank"] = range(1, len(P) + 1)
    ph[tag] = P
F = ph["frameshift"]
F[["rank", "phenocode", "phenostring", "category", "n_case", "n_control", "beta", "sebeta", "pval", "maf"]].to_csv(
    OUT / "pheweb_frameshift_all.tsv", sep="\t", index=False, float_format="%.6g")
nend = len(F)
preg_cat = F.phenocode.str.startswith("O15_")
res["pheweb"] = {
    "n_endpoints": int(nend), "n_endpoints_missense": int(len(ph["missense"])),
    "n_p5e8": int((F.pval < 5e-8).sum()), "n_p1e5": int((F.pval < 1e-5).sum()),
    "n_p1e5_pregnancy": int(((F.pval < 1e-5) & preg_cat).sum()),
    "n_pregnancy_endpoints": int(preg_cat.sum()),
    "bonferroni": 0.05 / nend, "n_bonferroni": int((F.pval < 0.05 / nend).sum()),
    "n_bonferroni_pregnancy": int(((F.pval < 0.05 / nend) & preg_cat).sum()),
    "top": [{"phenocode": r.phenocode, "p": float(r.pval), "beta": float(r.beta), "cases": int(r.n_case)}
            for r in F.head(6).itertuples()],
    "best_nonpregnancy": {k: (v.item() if hasattr(v, "item") else v) for k, v in
                          F.loc[~preg_cat].iloc[0][["phenocode", "phenostring", "pval", "beta"]].to_dict().items()},
}
# Both variants in the pregnancy endpoints and in hypertension outside pregnancy, from the summary-statistics files
# (PheWeb stores only results with P < 0.05, so it cannot show null results).
rows = []
for e in PREG + CONTRAST:
    f = DL / ("finngen_r12/region_O15_PREECLAMPS.tsv" if e == EP else f"finngen_r12/fgl1_{e}.tsv")
    S = pd.read_csv(f, sep="\t").rename(columns={"#chrom": "chrom"})
    for tag, pos, alt in (("frameshift", FS_POS, "AT"), ("missense", MS_POS, "A")):
        s = S[(S.pos == pos) & (S.alt == alt)]
        if len(s) != 1:
            raise SystemExit(f"ERROR: expected one row for the {tag} in {e}, found {len(s)}")
        r = s.iloc[0]
        lo, hi = ci(r.beta, r.sebeta)
        rows.append({"variant": tag, "phenocode": e, "cases": int(man.loc[e, "num_cases"]),
                     "controls": int(man.loc[e, "num_controls"]), "beta": float(r.beta), "se": float(r.sebeta),
                     "p": float(r.pval), "OR": math.exp(r.beta), "OR_lo": lo, "OR_hi": hi})
T = pd.DataFrame(rows)
T.to_csv(OUT / "pregnancy_endpoints.tsv", sep="\t", index=False, float_format="%.6g")
res["endpoints"] = {f"{r.variant}|{r.phenocode}": {"p": r.p, "beta": r.beta, "OR": r.OR, "OR_lo": r.OR_lo,
                                                   "OR_hi": r.OR_hi, "cases": r.cases} for r in T.itertuples()}
# Consistency: PheWeb and the summary-statistics file give the same pre-eclampsia result for the frameshift.
pe = F[F.phenocode == EP].iloc[0]
if abs(pe.beta - res["frameshift"]["beta"]) > 1e-4:
    raise SystemExit("ERROR: PheWeb and summary statistics disagree for the frameshift")

json.dump(res, open(OUT / "finngen.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: res[k] for k in ("frameshift", "missense", "windows", "second", "p1e6_span", "susie")}, indent=1))
print(json.dumps(res["pheweb"], indent=1)[:3000])
