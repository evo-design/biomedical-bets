"""Locus-level tables: look-ups of the two SOD3 lead variants in every cohort, colocalization of plasma SOD3 with plasma
CPZ and other traits, GTEx CPZ eQTL leads against plasma SOD3, linkage disequilibrium, and the regional plot data.

Inputs: region extracts under DATA/cpz-sod3-tail/dl/regions (00_fetch.py), GTEx and Ensembl JSON under dl/api, and
results/sod3_signal_variants.tsv (02_opentargets.py).

Outputs
  results/lookups.tsv          rs3796735 (per T allele) and rs3103067 (per G allele) in each study, with each study's
                               top variant in the region and the z expected from the UKB-PPP effect and the study's SE;
                               n is the study's initial sample size (GWAS Catalog study table) and n_variant the sample
                               size at the variant where the file reports one
  results/coloc.tsv            single-causal-variant colocalization of UKB-PPP plasma SOD3 with each other trait
  results/coloc_s1_variants.tsv  per-variant z of plasma SOD3 and plasma CPZ in the S1 window
  results/gtex_cpz_leads.tsv   the strongest CPZ eQTL of each GTEx v8 tissue and its plasma SOD3 effect, per allele
                               that raises CPZ
  results/ld.tsv               r and r2 between rs3796735-T and rs3103067-G in 1000 Genomes Europeans
  results/region_sod3.tsv      plasma SOD3 association across the region, with credible-set membership
  results/genes.tsv            MANE Select genes overlapping the region (for the regional plot)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (API, END, LEAD_ALLELE, LEAD_RS, MANE, S2_ALLELE, S2_RS, START, SUMSTATS, SUN_CPZ,  # noqa: E402
                    at_allele, coloc_abf, load_region, read_tsv, study_n, variant_n, write_tsv)

S1_WIN = (8_560_000, 8_640_000)
S2_WIN = (8_470_000, 8_540_000)
S2_FULL = (8_400_000, 8_540_000)   # sensitivity: also covers the upstream half of the Open Targets signal 2 credible set
LOYA = "GCST90470706"
studies = dict(SUMSTATS)
studies[SUN_CPZ[0]] = (SUN_CPZ[1], SUN_CPZ[2])
R = {acc: load_region(acc) for acc in studies}
loya = R[LOYA]
lead = at_allele(loya, LEAD_RS, LEAD_ALLELE)

# --- look-ups
rows = []
for acc, (lab, src) in studies.items():
    o = R[acc]
    n = study_n(acc)
    top = o.loc[o.p.idxmin()]
    for rs, al in ((LEAD_RS, LEAD_ALLELE), (S2_RS, S2_ALLELE)):
        h = at_allele(o, rs, al)
        ref = at_allele(loya, rs, al)
        rows.append({"accession": acc, "study": lab, "source": src, "n": n, "n_variant": variant_n(acc, rs),
                     "snp": rs, "allele": al,
                     "beta": h.beta, "se": h.se, "z": h.z, "p": h.p, "eaf": h.eaf,
                     "expected_z_ukbppp_effect": ref.beta / h.se,
                     "top_rsid": top.rsid, "top_pos": int(top.pos), "top_p": top.p, "n_rows": len(o)})
L = pd.DataFrame(rows)
L["n_variant"] = L["n_variant"].astype("Int64")
write_tsv(L, "lookups.tsv")
print(L[["study", "snp", "beta", "se", "p", "expected_z_ukbppp_effect"]].to_string())

# --- colocalization of plasma SOD3 (UKB-PPP) with other traits
pairs = [(SUN_CPZ[0], "S1", S1_WIN), (SUN_CPZ[0], "S2", S2_WIN), (SUN_CPZ[0], "S2_full", S2_FULL), ("GCST90453144", "S1", S1_WIN),
         ("GCST90162499", "S1", S1_WIN), ("GCST90426728", "S1", S1_WIN), ("GCST90942032", "S1", S1_WIN)]
crow = []
for acc, s, (a, b) in pairs:
    pp, m = coloc_abf(loya, R[acc], a, b)
    z1, z2 = m.beta_1 / m.se_1, m.z_2
    sigm = (z1.abs() > 5) | (z2.abs() > 5)
    top = m.sort_values("pp_shared", ascending=False).iloc[0]
    crow.append({"trait": studies[acc][0], "accession": acc, "signal": s, "start": a, "end": b,
                 "n_variants": len(m), "PP_H0": pp[0], "PP_H1": pp[1], "PP_H2": pp[2], "PP_H3": pp[3],
                 "PP_H4": pp[4], "n_strong": int(sigm.sum()),
                 "z_corr_strong": float(np.corrcoef(z1[sigm], z2[sigm])[0, 1]) if sigm.sum() > 2 else np.nan,
                 "top_shared_variant": top.key, "top_shared_pp": top.pp_shared,
                 "lead_sod3": m.loc[z1.abs().idxmax(), "rsid_1"], "lead_other": m.loc[z2.abs().idxmax(), "rsid_1"]})
    if acc == SUN_CPZ[0] and s == "S1":
        write_tsv(pd.DataFrame({"pos": m.pos_1, "rsid": m.rsid_1, "ea": m.ea_1, "z_sod3": z1, "z_cpz": z2,
                                "pp_shared": m.pp_shared}).sort_values("pos"), "coloc_s1_variants.tsv")
C = pd.DataFrame(crow)
write_tsv(C, "coloc.tsv")
print(C[["trait", "signal", "n_variants", "PP_H3", "PP_H4", "z_corr_strong", "lead_sod3", "lead_other"]].to_string())

# --- credible-set membership of each variant (Open Targets SuSiE-inf sets of UKB-PPP SOD3)
sv = read_tsv("sod3_signal_variants.tsv")
sv["pos"] = sv.variantId.str.split("_").str[1].astype(int)
sv["a"] = sv.variantId.str.split("_").str[2]
sv["b"] = sv.variantId.str.split("_").str[3]
sv["key"] = sv.pos.astype(str) + ":" + [":".join(sorted([x, y])) for x, y in zip(sv.a, sv.b)]
member = dict(zip(sv.key, sv.signal))
pipd = dict(zip(sv.key, sv.posteriorProbability))

# --- GTEx v8 CPZ eQTLs: the strongest per tissue, with the plasma SOD3 effect of the CPZ-raising allele
e = pd.DataFrame(json.loads((API / "gtex_v8_eqtl_CPZ.json").read_text())["data"])
parts = e.variantId.str.split("_", expand=True)
e["pos"], e["ref"], e["alt"] = parts[1].astype(int), parts[2], parts[3]
e["key"] = e.pos.astype(str) + ":" + [":".join(sorted([x, y])) for x, y in zip(e.ref, e.alt)]
e = e.sort_values(["tissueSiteDetailId", "pValue", "variantId"])
grow = []
for t, g in e.groupby("tissueSiteDetailId"):
    r = g.iloc[0]
    raise_allele = r.alt if r.nes > 0 else r.ref
    h = loya[loya.key == r.key]
    if len(h) == 1:
        h = h.iloc[0]
        b = h.beta if h.ea == raise_allele else -h.beta
        z = h.z if h.ea == raise_allele else -h.z
        p = h.p
    else:
        b = z = p = np.nan
    grow.append({"tissue": t, "n_sig_variants": len(g), "variant": r.variantId, "rsid": r.snpId,
                 "eqtl_p": r.pValue, "abs_nes": abs(r.nes), "cpz_raising_allele": raise_allele,
                 "sod3_beta_cpz_raising": b, "sod3_z_cpz_raising": z, "sod3_p": p,
                 "sod3_signal": member.get(r.key, ""), "sod3_pip": pipd.get(r.key, 0.0)})
G = pd.DataFrame(grow).sort_values(["eqtl_p", "tissue"])
write_tsv(G, "gtex_cpz_leads.tsv")
print(G.to_string())

# --- LD between the two curated SOD3 leads (1000 Genomes phase 3 Europeans, phased genotypes)
pop = json.loads((API / "ensembl_pop_EUR.json").read_text())
eur = {d["name"] for d in pop[0]["individuals"]}
hap = {}
for rs, al in ((LEAD_RS, LEAD_ALLELE), (S2_RS, S2_ALLELE)):
    v = json.loads((API / f"ensembl_gt_{rs}.json").read_text())
    hap[rs] = {d["sample"]: [int(x == al) for x in d["genotype"].split("|")]
               for d in v["genotypes"] if d["sample"] in eur and "|" in d["genotype"]}
common = sorted(set(hap[LEAD_RS]) & set(hap[S2_RS]))
x = np.array([h for s in common for h in hap[LEAD_RS][s]])
y = np.array([h for s in common for h in hap[S2_RS][s]])
r = float(np.corrcoef(x, y)[0, 1])
write_tsv(pd.DataFrame([{"snpA": LEAD_RS, "alleleA": LEAD_ALLELE, "snpB": S2_RS, "alleleB": S2_ALLELE,
                         "n_haplotypes": len(x), "freqA": x.mean(), "freqB": y.mean(), "r": r, "r2": r * r}]),
          "ld.tsv")
print(f"LD {LEAD_RS}-{S2_RS}: r {r:.3f}, r2 {r * r:.4f} ({len(x)} haplotypes)")

# --- regional association of plasma SOD3
reg = loya[["pos", "rsid", "ea", "oa", "beta", "se", "p", "z", "key"]].copy()
reg["mlog10p"] = -np.log10(reg.p.clip(lower=1e-300))
reg["signal"] = reg.key.map(member).fillna("")
reg["pip"] = reg.key.map(pipd).fillna(0.0)
write_tsv(reg.drop(columns="key"), "region_sod3.tsv")
print(f"lead {LEAD_RS}-{LEAD_ALLELE}: beta {lead.beta:.6f} se {lead.se:.6f} p {lead.p:.3g} eaf {lead.eaf:.3f}; "
      f"two-sided p from z {2 * norm.sf(abs(lead.z)):.3g}")

# --- genes in the region (MANE Select v1.5)
M = pd.read_csv(MANE, sep="\t", dtype=str)
M = M[(M.MANE_status == "MANE Select") & M.GRCh38_chr.str.startswith("NC_000004.")].copy()
M["start"], M["end"] = M.chr_start.astype(int), M.chr_end.astype(int)
M = M[(M.end > START) & (M.start < END)].sort_values("start")
write_tsv(M[["symbol", "start", "end", "chr_strand"]], "genes.tsv")
S = pd.read_csv(MANE, sep="\t", dtype=str)
S = S[(S.MANE_status == "MANE Select") & (S.symbol == "SOD3")].copy()
S["start"], S["end"] = S.chr_start.astype(int), S.chr_end.astype(int)
S["distance_from_lead_mb"] = (S.start - 8_597_705) / 1e6
write_tsv(S[["symbol", "start", "end", "chr_strand", "distance_from_lead_mb"]], "sod3_gene.tsv")
