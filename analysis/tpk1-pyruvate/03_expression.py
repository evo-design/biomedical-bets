"""Step 03: TPK1 expression effects of the two lead variants (T alleles of rs10232406 and rs7806443).

  eQTLGen phase 1 blood cis-eQTLs (FDR 0.05 file): z score of the T allele on TPK1 and every other gene at the leads
  GTEx v8 portal: significant single-tissue eQTLs at the leads (normalized effect size of the alternate allele, T)

Writes results/eqtlgen.tsv, results/gtex_eqtl.tsv and results/expression.json.
"""
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "tpk1-pyruvate" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
LEADS = {"rs10232406": ("chr7_144831518_A_T_b38", "T"), "rs7806443": ("chr7_144851977_C_T_b38", "T")}

# ------------------------------------------------------------------ eQTLGen (GRCh37 positions; matched by rsID)
EQ = DL / "eqtlgen" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
gz = subprocess.Popen(["gzip", "-dc", str(EQ)], stdout=subprocess.PIPE)
pat = [a for rs in LEADS for a in ("-e", f"\t{rs}\t")]
txt = subprocess.run(["grep", "-F", *pat], stdin=gz.stdout, capture_output=True, text=True, check=False)
gz.stdout.close()
gz.wait()
if gz.returncode != 0 or txt.returncode not in (0, 1) or not txt.stdout.strip():
    raise RuntimeError(f"eQTLGen read failed or empty: {txt.stderr[:500]}")
with subprocess.Popen(["gzip", "-dc", str(EQ)], stdout=subprocess.PIPE, text=True) as h:
    hdr = h.stdout.readline().rstrip("\n").split("\t")
    h.kill()
rows = [l.split("\t") for l in txt.stdout.rstrip("\n").split("\n")]
eq = pd.DataFrame(rows, columns=hdr)
eq = eq[eq.SNP.isin(LEADS)].copy()
for c in ["Pvalue", "Zscore", "NrSamples"]:
    eq[c] = pd.to_numeric(eq[c])
eq["z_T"] = eq.apply(lambda r: r.Zscore if r.AssessedAllele == LEADS[r.SNP][1] else -r.Zscore, axis=1)
eq = eq.sort_values(["SNP", "Pvalue", "GeneSymbol"]).reset_index(drop=True)
eq.to_csv(RES / "eqtlgen.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ GTEx v8 significant eQTLs at the leads
gt = []
for rs, (vid, alt) in LEADS.items():
    d = json.load(open(DL / "gtex" / f"eqtl_{vid}.json"))["data"]
    for r in d:
        gt.append({"variant": rs, "gene": r["geneSymbol"], "tissue": r["tissueSiteDetailId"], "nes_T": r["nes"], "p": r["pValue"]})
gt = pd.DataFrame(gt).sort_values(["variant", "gene", "tissue"]).reset_index(drop=True)
gt.to_csv(RES / "gtex_eqtl.tsv", sep="\t", index=False)

S = {}
for rs in LEADS:
    e = eq[(eq.SNP == rs) & (eq.GeneSymbol == "TPK1")]
    if len(e) != 1:
        raise RuntimeError(f"eQTLGen TPK1 rows for {rs}: {len(e)}")
    g = gt[(gt.variant == rs) & (gt.gene == "TPK1")]
    o = gt[(gt.variant == rs) & (gt.gene != "TPK1")]
    S[rs] = {"eqtlgen_z": float(e.z_T.iloc[0]), "eqtlgen_n": int(e.NrSamples.iloc[0]), "eqtlgen_p": float(e.Pvalue.iloc[0]),
             "eqtlgen_other_genes": sorted(eq[(eq.SNP == rs) & (eq.GeneSymbol != "TPK1")].GeneSymbol.unique().tolist()),
             "gtex_tpk1_tissues": int(len(g)), "gtex_tpk1_negative": int((g.nes_T < 0).sum()),
             "gtex_tpk1_nes_min": float(g.nes_T.min()), "gtex_tpk1_nes_max": float(g.nes_T.max()),
             "gtex_other_genes": sorted(o.gene.unique().tolist())}
json.dump(S, open(RES / "expression.json", "w"), indent=1, sort_keys=True)
print(json.dumps(S, indent=1))
