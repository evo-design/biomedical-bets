"""UK Biobank Olink (UKB-PPP, Loya et al. 2025): CCL28 and other proteins at the GPR1 and CMKLR1 variants.

Writes results/loya_variants.tsv (effects of the four variants on CCL28, chemerin, ADAM23, CKMT1A/B, RBP2),
results/chemokine_panel.tsv (all 40 Olink chemokines at rs3732083-C, rs4673345-G, and rs141421422-C; PF4 and PPBP are
CXCL4 and CXCL7 under their gene symbols),
results/coloc.tsv (CCL28 against ADAM23 and chemerin), results/adam23_check.tsv (CCL28 at ADAM23's own lead), and
results/locus.tsv (CCL28 and ADAM23 association across chr2:205.8-206.6 Mb, for the figure)."""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, REGIONS, V, acc_of, at, coloc_abf, load, write_tsv

studies = pd.read_csv(DL / "gwascat" / "studies_39789286.tsv", sep="\t")
pat = re.compile(r"^((?:CCL|CXCL|XCL)\d+|CX3CL1|PF4|PPBP) protein levels$")  # PF4 = CXCL4, PPBP = CXCL7
chem = studies[studies.trait.str.match(pat)].copy()
chem["protein"] = chem.trait.str.replace(" protein levels", "", regex=False)
chem = chem.sort_values("protein").reset_index(drop=True)
loya = REGIONS[REGIONS.cohort == "loya"]
missing = sorted(set(chem.accession) - set(loya.acc))
if missing:
    raise SystemExit(f"chemokine accessions without cached windows: {missing}")
print(f"{len(chem)} Olink chemokine assays in the UKB-PPP study list")

# Chemokine panel at the three receptor variants
rows = []
for r in chem.itertuples():
    for rs in ["rs3732083", "rs4673345", "rs141421422"]:
        ch, pos, al = V[rs]
        e = at(load(r.accession, ch), pos, al)
        if e is None:
            raise SystemExit(f"{rs} absent from {r.protein} ({r.accession})")
        rows.append(dict(protein=r.protein, acc=r.accession, variant=rs, allele=al, **e))
panel = pd.DataFrame(rows).sort_values(["variant", "protein"]).reset_index(drop=True)
write_tsv(panel, "chemokine_panel.tsv")
for rs in ["rs3732083", "rs4673345", "rs141421422"]:
    s = panel[panel.variant == rs].set_index("protein").z
    big = sorted(s[s.abs() > 2].index)
    print(f"{rs}: |z| > 2 in {big}; largest other |z| {s.drop('CCL28').abs().max():.2f}")

# Other proteins at the four variants
prots = {"CCL28": "CCL28", "RARRES2": "chemerin", "ADAM23": "ADAM23", "CKMT1": "CKMT1A/B", "RBP2": "RBP2",
         "SELPLG": "SELPLG"}
rows = []
for p, label in prots.items():
    for rs, (ch, pos, al) in V.items():
        r = loya[(loya.protein == p) & (loya.chrom == ch)]
        if r.empty:
            continue
        e = at(load(r.acc.iloc[0], ch), pos, al)
        if e is None:
            continue
        rows.append(dict(protein=p, label=label, variant=rs, allele=al, acc=r.acc.iloc[0], **e))
lv = pd.DataFrame(rows).sort_values(["protein", "variant"]).reset_index(drop=True)
write_tsv(lv, "loya_variants.tsv")
print(lv[["protein", "variant", "beta", "z", "p"]].to_string(index=False))

# CCL28 against ADAM23 and chemerin across the GPR1 region
C = load(acc_of("loya", "CCL28", "gpr1wide"), "2")
A = load(acc_of("loya", "ADAM23", "gpr1wide"), "2")
R = load(acc_of("loya", "RARRES2", "gpr1wide"), "2")
res = []
for lo, hi, lab in [(205800000, 206600000, "chr2:205.8-206.6 Mb"), (206100000, 206300000, "chr2:206.1-206.3 Mb")]:
    sub = lambda d: d[(d.base_pair_location >= lo) & (d.base_pair_location <= hi)]
    for a, b, na, nb in [(C, A, "CCL28", "ADAM23"), (C, R, "CCL28", "chemerin")]:
        res.append(dict(trait1=na, trait2=nb, window=lab, **coloc_abf(sub(a), sub(b))))
co = pd.DataFrame(res)
write_tsv(co, "coloc.tsv")
print(co.to_string(index=False))

# ADAM23's own strongest variant in the window, and CCL28 there
k = ["chromosome", "base_pair_location", "effect_allele", "other_allele"]
m = C[k + ["rsid", "beta", "z", "p_value"]].merge(A[k + ["beta", "z", "p_value"]], on=k, suffixes=("_ccl28", "_adam23"))
top_a = m.loc[m.z_adam23.abs().idxmax()]
top_c = m.loc[m.z_ccl28.abs().idxmax()]
chk = pd.DataFrame([dict(which="ADAM23 lead", **top_a.to_dict()), dict(which="CCL28 lead", **top_c.to_dict())])
write_tsv(chk, "adam23_check.tsv")
print(chk[["which", "rsid", "base_pair_location", "effect_allele", "z_ccl28", "z_adam23"]].to_string(index=False))

# Locus table for the figure
loc = m[["base_pair_location", "rsid", "effect_allele", "other_allele", "z_ccl28", "p_value_ccl28", "z_adam23",
         "p_value_adam23"]].sort_values(["base_pair_location", "effect_allele"]).reset_index(drop=True)
write_tsv(loc, "locus.tsv")
print(f"locus: {len(loc)} variants; CCL28 p < 5e-8 at {(loc.p_value_ccl28 < 5e-8).sum()}")
