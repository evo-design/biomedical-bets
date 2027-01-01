"""Pan-UK Biobank: serum AST, ALT, GGT, and ALP at the two haplotype variants (European-ancestry analysis).

Effects are on inverse-rank-normalized enzyme activities, per copy of the T allele (the haplotype allele; the files
report the alternate allele, which is T at both positions). Writes results/panukb.tsv (European ancestry) and
results/panukb_ancestry.tsv (the same rows for every ancestry group and the cross-ancestry meta-analysis)."""
import math
import sys
from pathlib import Path

from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, HAP_ALLELE, OTHER_ALLELE, PANUKB, RES, VARIANTS, read_tsv, write_tsv

out = []
for code, name in PANUKB.items():
    rows = read_tsv(DL / "panukb" / f"biomarkers-{code}.tsv")
    for rs, (_, pos37) in VARIANTS.items():
        m = [x for x in rows if x["chr"] == "12" and int(x["pos"]) == pos37]
        if len(m) != 1:
            raise SystemExit(f"{name}: {len(m)} rows for {rs}")
        x = m[0]
        if (x["ref"], x["alt"]) != (OTHER_ALLELE, HAP_ALLELE):
            raise SystemExit(f"{name} {rs}: unexpected alleles {x['ref']}>{x['alt']}")
        if x["low_confidence_EUR"] != "false":
            raise SystemExit(f"{name} {rs}: flagged low confidence in Europeans")
        beta, se = float(x["beta_EUR"]), float(x["se_EUR"])
        p = 10 ** -float(x["neglog10_pval_EUR"])
        z = beta / se
        out.append(dict(enzyme=name, field=code, variant=rs, beta=beta, se=se, z=z, p=p,
                        lo=beta - 1.959964 * se, hi=beta + 1.959964 * se, af_eur=float(x["af_EUR"]),
                        p_check=2 * stats.norm.sf(abs(z))))
        if not math.isclose(out[-1]["p"], out[-1]["p_check"], rel_tol=0.05):
            print(f"WARN {name} {rs}: reported P {out[-1]['p']:.3g} vs normal P {out[-1]['p_check']:.3g}")
write_tsv(RES / "panukb.tsv", out, ["variant", "enzyme", "field", "beta", "se", "z", "p", "lo", "hi", "af_eur"])

# every ancestry group of the release and the cross-ancestry meta-analysis (rows missing in a group are written as NA)
anc = []
for code, name in PANUKB.items():
    rows = read_tsv(DL / "panukb" / f"biomarkers-{code}.tsv")
    for rs, (_, pos37) in VARIANTS.items():
        x = [r for r in rows if r["chr"] == "12" and int(r["pos"]) == pos37][0]
        for g in ("meta", "AFR", "AMR", "CSA", "EAS", "EUR", "MID"):
            if x.get(f"beta_{g}", "NA") in ("NA", ""):
                anc.append(dict(enzyme=name, variant=rs, group=g, beta=float("nan"), se=float("nan"), p=float("nan"),
                                af=float("nan"), low_confidence="NA"))
                continue
            anc.append(dict(enzyme=name, variant=rs, group=g, beta=float(x[f"beta_{g}"]), se=float(x[f"se_{g}"]),
                            p=10 ** -float(x[f"neglog10_pval_{g}"]), af=float(x[f"af_{g}"]),
                            low_confidence=x.get(f"low_confidence_{g}", "NA")))
write_tsv(RES / "panukb_ancestry.tsv", anc, ["variant", "enzyme", "group", "beta", "se", "p", "af", "low_confidence"])
for r in out:
    print(f"{r['variant']:11s} {r['enzyme']:4s} beta {r['beta']:+.5f} se {r['se']:.5f} z {r['z']:+.2f} p {r['p']:.3g} "
          f"95% CI {r['lo']:+.4f} to {r['hi']:+.4f} af {r['af_eur']:.4f}")
