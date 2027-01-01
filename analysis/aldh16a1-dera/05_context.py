"""Step 5: interaction resources, plasma genetics, and shared fitness effects.

OpenCell (Cho et al. 2022): endogenously tagged ALDH16A1 pulled down from HEK293T cells; interaction stoichiometry
of each prey and its percentile among all OpenCell interactions. hu.MAP 3.0 (Fischer et al. 2025): complexes that
contain both proteins and their confidence (1 is the highest of six confidence levels). Plasma DERA (Suhre et al. 2025): effect of
the ALDH16A1-lowering allele rs13394-T and the strongest variant within 500 kb of DERA. DepMap 24Q4: correlation of
ALDH16A1 and DERA knockout effects across cell lines.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd

from common import CLIENT, DL, PARTNER, write_tsv

oc = pd.read_csv(DL / "context" / "opencell-protein-interactions.csv")
oc["stoich_percentile"] = oc.interaction_stoichiometry.rank(pct=True) * 100
bait = oc[oc.target_gene_name == PARTNER].sort_values("interaction_stoichiometry", ascending=False)
bait = bait.assign(all_interactions=len(oc))
write_tsv(bait[["target_gene_name", "interactor_gene_name", "interaction_stoichiometry", "abundance_stoichiometry",
                "stoich_percentile", "all_interactions"]], "opencell_aldh16a1.tsv")
print(bait[["interactor_gene_name", "interaction_stoichiometry", "stoich_percentile"]].to_string(index=False))
print("DERA as bait:", int((oc.target_gene_name == CLIENT).sum()))

hm = pd.read_csv(DL / "context" / "hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv")
genes = hm.genenames.str.split()
both = hm[genes.apply(lambda g: PARTNER in g and CLIENT in g)].copy()
both["members"] = both.genenames.str.split().str.len()
write_tsv(both[["HuMAP3_ID", "ComplexConfidence", "members", "genenames"]].assign(all_complexes=len(hm)),
          "humap3_complexes.tsv")
print(both[["HuMAP3_ID", "ComplexConfidence", "members", "genenames"]].to_string(index=False))

# Plasma DERA (mass spectrometry, Suhre et al. 2025, GWAS Catalog GCST90571175; GRCh38; headerless tabix extracts).
cols = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "p_value", "variant_id", "rsid", "n"]
plasma = DL / "plasma"
lead = pd.read_csv(plasma / "GCST90571175_19_49300000_49600000.tsv", sep="\t", header=None).iloc[:, :11]
lead.columns = cols
cis = pd.read_csv(plasma / "GCST90571175_12_15400000_16550000.tsv", sep="\t", header=None).iloc[:, :11]
cis.columns = cols
if lead.empty or cis.empty:
    raise SystemExit("empty plasma extract")
snp = lead[lead.rsid == "rs13394"]
if len(snp) != 1:
    raise SystemExit(f"rs13394 rows: {len(snp)}")
snp = snp.iloc[0]
# The HipSci lead variant rs13394 (19_49950298_C_T, GRCh37) lowers ALDH16A1 with its T allele; orient to T.
sign = 1 if snp.effect_allele == "T" else -1
best = cis.loc[cis.p_value.idxmin()]
rows = [
    {"test": "rs13394_T", "beta": sign * snp.beta, "se": snp.standard_error, "p": snp.p_value, "n": int(snp.n),
     "variants": 1},
    {"test": "DERA_cis_min_p", "beta": best.beta, "se": best.standard_error, "p": best.p_value, "n": int(best.n),
     "variants": len(cis), "below_1e5": int((cis.p_value < 1e-5).sum()), "best_rsid": best.rsid},
]
write_tsv(pd.DataFrame(rows), "plasma_dera.tsv")
print(pd.DataFrame(rows).to_string(index=False))

# Shared fitness effects (DepMap 24Q4 Chronos gene effects): Pearson r of ALDH16A1 and DERA knockout effects across
# cell lines, and the rank of ALDH16A1 among all genes by correlation with DERA.
import numpy as np  # noqa: E402

ge = pd.read_csv(DL / "depmap" / "CRISPRGeneEffect.csv", index_col=0)
ge.columns = [c.split(" (")[0] for c in ge.columns]
ok = ge[PARTNER].notna() & ge[CLIENT].notna()
r = float(np.corrcoef(ge.loc[ok, PARTNER], ge.loc[ok, CLIENT])[0, 1])
allr = ge.corrwith(ge[CLIENT]).drop(CLIENT).dropna()
write_tsv(pd.DataFrame([{"gene_a": PARTNER, "gene_b": CLIENT, "pearson_r": r, "lines": int(ok.sum()),
                         "rank_among_dera_partners": int((allr >= allr[PARTNER]).sum()), "genes": len(allr)}]),
          "coessentiality.tsv")
print("co-essentiality r", round(r, 3), "lines", int(ok.sum()), "rank", int((allr >= allr[PARTNER]).sum()), len(allr))
