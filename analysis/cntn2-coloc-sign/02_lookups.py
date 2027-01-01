"""Step 2: look up every cis CNTN2 pQTL lead in FinnGen hard cardiovascular disease and Pan-UK Biobank ischemic
heart disease.

Instruments are the leads of the UKB-PPP Olink CNTN2 credible sets on chromosome 1 (cis), ranked by log Bayes factor.
For each lead: Olink marginal (reported) and conditional betas, EAF, PIP, and the opposite-sign quality flag;
FinnGen R12 I9_CVD_HARD (GRCh38, log odds per alternative allele) and Pan-UK Biobank phecode 411 (GRCh37 after
liftover, European-ancestry columns), matched on position and ref/alt (or swapped).

Output (results/): instruments.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import CHR, DL, FLAG, RES, lift, load_chain, read_region, write_tsv  # noqa: E402

sets = pd.read_csv(RES / "cntn2_sets.tsv", sep="\t")
mem = pd.read_csv(RES / "cntn2_members.tsv.gz", sep="\t", keep_default_na=False, na_values=[""])
cis = sets[sets["chromosome"].astype(str) == CHR].copy()
ld = mem.merge(cis[["id", "leadVariantId"]], left_on=["credibleSetId", "variantId"],
               right_on=["id", "leadVariantId"], how="inner")
if len(ld) != len(cis):
    raise RuntimeError(f"lead rows {len(ld)} != cis sets {len(cis)}")
ins = cis[["id", "rank_cis", "leadVariantId", "logBayesFactor"]].merge(
    ld[["credibleSetId", "reportedBeta", "reportedStandardError", "conditionalBeta", "conditionalStandardError",
        "effectAlleleFrequency", "posteriorProbability", "qualityControls"]],
    left_on="id", right_on="credibleSetId").drop(columns=["credibleSetId"])
ins = ins.rename(columns={"id": "credibleSetId", "leadVariantId": "variantId", "reportedBeta": "b_marg",
                          "reportedStandardError": "se_marg", "conditionalBeta": "b_cond",
                          "conditionalStandardError": "se_cond", "effectAlleleFrequency": "eaf_olink",
                          "posteriorProbability": "pip"})
ins["flag_opposite"] = ins["qualityControls"].fillna("").str.contains(FLAG, regex=False)
ins = ins.drop(columns=["qualityControls"])
ins["pos"] = ins["variantId"].str.split("_").str[1].astype(int)
ins[["ref", "alt"]] = ins["variantId"].str.split("_", expand=True)[[2, 3]]
ins["palindromic"] = [{r, a} in ({"A", "T"}, {"C", "G"}) for r, a in zip(ins["ref"], ins["alt"])]


def match(df, pos, ref, alt, beta, se, pcol=None, nlp=None, afcol=None, rscol=None):
    m = df[(df["pos"] == pos) & (((df["ref"] == ref) & (df["alt"] == alt)) | ((df["ref"] == alt) & (df["alt"] == ref)))]
    if len(m) == 0:
        return None
    if len(m) > 1:
        raise RuntimeError(f"several rows at {pos} {ref}/{alt}")
    r = m.iloc[0]
    flip = r["ref"] == alt
    b = float(r[beta]) * (-1 if flip else 1)
    p = float(r[pcol]) if pcol else 10 ** (-float(r[nlp]))
    af = float(r[afcol]) if afcol and pd.notna(r[afcol]) else None
    if af is not None and flip:
        af = 1 - af
    return {"beta": b, "se": float(r[se]), "p": p, "af": af, "flip": bool(flip),
            "rsid": r[rscol] if rscol else None}


fg = read_region(DL / "finngen" / "I9_CVD_HARD_cntn2.tsv.gz")
fg["pos"] = fg["pos"].astype(int)
pk = read_region(DL / "panukb" / "phecode-411-both_sexes_cntn2.tsv.gz")
pk["pos"] = pk["pos"].astype(int)
pk = pk[pk["beta_EUR"].notna()].copy()
pk["af_EUR"] = pd.to_numeric(pk["af_controls_EUR"])
blocks = load_chain(DL / "ucsc" / "hg38ToHg19.over.chain.gz", "chr1")

rows = []
for _, r in ins.iterrows():
    out = r.to_dict()
    f = match(fg, r["pos"], r["ref"], r["alt"], "beta", "sebeta", pcol="pval", afcol="af_alt", rscol="rsids")
    if f:
        out.update({f"fg_{k}": v for k, v in f.items()})
    c37, p37, strand = lift(blocks, int(r["pos"]))
    if c37 != CHR or strand != "+":
        raise RuntimeError(f"{r['variantId']} lifts to {c37}:{p37} ({strand})")
    out["pos37"] = p37
    k = match(pk, p37, r["ref"], r["alt"], "beta_EUR", "se_EUR", nlp="neglog10_pval_EUR", afcol="af_EUR")
    if k:
        out.update({f"pk_{kk}": v for kk, v in k.items() if kk != "rsid"})
    rows.append(out)
ins = pd.DataFrame(rows).sort_values("rank_cis").reset_index(drop=True)
write_tsv(ins, RES / "instruments.tsv")
pd.set_option("display.width", 250)
print(ins[["rank_cis", "variantId", "fg_rsid", "b_marg", "b_cond", "flag_opposite", "eaf_olink", "fg_af", "pk_af",
           "fg_beta", "fg_p", "pk_beta", "pk_p"]].to_string())
