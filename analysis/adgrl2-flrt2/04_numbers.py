"""Collect every number shown on the page into numbers.json (values at full precision; the page rounds them)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES

ov = pd.read_csv(RES / "olink_variants.tsv", sep="\t")
so = pd.read_csv(RES / "somascan.tsv", sep="\t")
meta = pd.read_csv(RES / "somascan_meta.tsv", sep="\t").iloc[0]
aw = pd.read_csv(RES / "aptamer_windows.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
lg = pd.read_csv(RES / "locus_genes.tsv", sep="\t")
loc = pd.read_csv(RES / "locus.tsv", sep="\t")
lead = pd.read_csv(RES / "gtex_liver_lead.tsv", sep="\t")
g35 = pd.read_csv(RES / "gtex_rs35872772.tsv", sep="\t")
vep = pd.read_csv(RES / "variant_consequences.tsv", sep="\t")
ss = pd.read_csv(RES / "study_sizes.tsv", sep="\t").set_index("accession").initial_sample_size


def row(df, **kw):
    r = df
    for k, v in kw.items():
        r = r[r[k] == v]
    assert len(r) == 1, kw
    return r.iloc[0]


def eff(r):
    return {"beta": r.beta, "se": r.se, "z": r.z, "p": r.p, "eaf": r.eaf, "eaf_pct": 100 * r.eaf}


N = {"ukb_n": int(ss["GCST90469248"].split(" ")[0].replace(",", "")),
     "png_n": int(ss["GCST90059963"].split(" ")[0].replace(",", ""))}
N["olink"] = {f"{r.cohort}_{r.protein}_{r.variant}": eff(r) for r in ov.itertuples()}
u = row(ov, cohort="UKB-PPP", protein="FLRT2", variant="rs3748770")
N["olink_variance_explained_pct"] = 100 * 2 * u.eaf * (1 - u.eaf) * u.beta ** 2  # SD-scale effect, so var(FLRT2) = 1
N["tenm2_ld_r2"] = float(pd.read_csv(RES / "ld_tenm2.tsv", sep="\t").r2.iloc[0])
N["somascan"] = {f"{r.cohort}_{r.protein}_{r.acc}": dict(eff(r), n=int(r.n), sd_scale_beta=r.sd_scale_beta)
                 for r in so[so.variant == "rs3748770"].itertuples()}
N["somascan_meta"] = {k: (float(v) if not isinstance(v, str) else v) for k, v in meta.items()}
N["aptamer_windows"] = {r.window: {"n_variants": int(r.n_variants), "top_z": r.top_z, "top_p": r.top_p,
                                   "n_p_lt_5e8": int(r.n_p_lt_5e8)} for r in aw.itertuples()}
N["gtex"] = {f"{r.release}_{r.tissue}": {"nes": r.nes, "p": r.p} for r in gt.itertuples()}
N["gtex_n_pairs"] = {rel: int((gt.release == rel).sum()) for rel in ["v8", "v10"]}
a = row(lg, external_name="ADGRL2")
N["locus"] = {"bp_upstream_tss": int(a.bp_upstream_of_canonical_tss), "r2_rs3811468": a.r2_rs3748770_rs3811468,
              "n_genes_500kb": int(lg.within_500kb_of_rs3748770.sum()), "n_variants": len(loc),
              "n_gws": int((loc.p_value < 5e-8).sum())}
l1 = row(lead, rank=1)
N["gtex_v8_liver_lead"] = {"rsid": l1.rsid, "variant": l1.variant, "nes": l1.nes, "p": l1.p,
                           "n_independent": len(lead)}
N["rs35872772_gtex"] = {r.release: {"in_gtex": bool(r.in_gtex), "n_eqtl": int(r.n_eqtl)} for r in g35.itertuples()}
N["vep"] = {r.rsid: {"gene": r.gene, "consequence": r.consequence,
                     "amino_acids": r.amino_acids if isinstance(r.amino_acids, str) else "",
                     "protein_start": int(r.protein_start) if pd.notna(r.protein_start) else None}
            for r in vep.itertuples()}
with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True, default=lambda o: o.item())  # numpy scalars to Python numbers
    f.write("\n")
print(json.dumps({k: N[k] for k in ["olink_variance_explained_pct", "tenm2_ld_r2", "locus"]}, indent=1, default=lambda o: o.item()))
