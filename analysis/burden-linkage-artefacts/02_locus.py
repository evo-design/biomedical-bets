#!/usr/bin/env python3
"""Step 2: does a stronger linked variant account for each loss-of-function variant's single-variant signal?

For each of the four variants, using FinnGen release 12 single-variant summary statistics (+/- 1 Mb) and r2 from the
FinnGen LD server (SISu v4.2 panel, r2 >= 0.01 within the same window):

1. Approximate two-variant conditioning (summary statistics only): z(L | X) = (z_L - r z_X) / sqrt(1 - r2), for every
   linked variant X with summary statistics. The LD server reports r2 without a sign; the sign of r is inferred from
   the allele frequencies, because for a rare variant and a more common one only one sign can reach the observed r2:
       max r2 with r > 0 : p_lo (1 - p_hi) / (p_hi (1 - p_lo))
       max r2 with r < 0 : pL pX / ((1 - pL)(1 - pX))
   The sign is called when the observed r2 exceeds 1.5 times the other sign's maximum (and is within 3 times its own
   maximum, allowing for the panel's allele frequencies); otherwise it is left undetermined and the pair is skipped.
   Reported: conditioning on the most strongly associated linked variant (largest |z|), and on the linked variant that
   leaves the smallest |z| (the best single explanation).
2. The reverse direction for the same pair: if the loss-of-function variant were the only cause, the linked variant's
   expected |z| would be sqrt(r2) |z_L|; compared with its observed |z|.
3. The locus lead (largest |z| in the window) and its r2 with the loss-of-function variant.
4. SuSiE fine-mapping: for gallstones, the posterior inclusion probability (PIP) of the PLEKHH2 variant, every 95%
   credible set in the fine-mapped region with its top variant and whether it lies in ABCG5/ABCG8 +/- 250 kb, and the
   positive control ABCG8 p.Asp19His (rs11887534); for type 1 diabetes and lichen sclerosus, the number of fine-mapped
   rows in the MHC; for familial hypercholesterolaemia, the DHPS variant's PIP and credible set.
Outputs: results/conditional.tsv, results/conditional_all_<gene>.tsv, results/regional_<gene>.tsv,
results/susie_cholelith_cs.tsv, results/numbers_02.json.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from common import CASES, CONTROL, FG, DL, RES, read_json, write_json

num = {}


def maxr2(pL, pX):
    lo, hi = min(pL, pX), max(pL, pX)
    pos = lo * (1 - hi) / (hi * (1 - lo))
    neg = pL * pX / ((1 - pL) * (1 - pX)) if pL + pX <= 1 else (1 - pL) * (1 - pX) / (pL * pX)
    return pos, neg


def sign_of_r(r2, pL, pX):
    pos, neg = maxr2(pL, pX)
    if r2 > 1.5 * neg and r2 <= 3 * pos:
        return 1
    if r2 > 1.5 * pos and r2 <= 3 * neg:
        return -1
    return 0


def load_ss(endpoint):
    G = pd.read_csv(FG / f"ss_{endpoint}.tsv", sep="\t", dtype={"chrom": str})
    G["v"] = G.chrom + ":" + G.pos.astype(str) + ":" + G.ref + ":" + G.alt
    G = G[(G.sebeta > 0) & G.beta.notna()].copy()
    G["z"] = G.beta / G.sebeta
    return G.reset_index(drop=True)


rows = []
for c in CASES + [CONTROL]:
    g = c["gene"]
    G = load_ss(c["endpoint"])
    L = G[G.v == c["variant"]]
    if len(L) != 1:
        raise RuntimeError(f"{g}: variant {c['variant']} found {len(L)} times in the summary statistics")
    L = L.iloc[0]
    zL, pL = float(L.z), float(L.af_alt)
    ld = pd.DataFrame(read_json(DL / "ld" / f"ld_{g}.json")["ld"])
    if len(ld) == 0:
        raise RuntimeError(f"{g}: LD server returned no partners")
    if set(ld.variation1) != {c["variant"]}:
        raise RuntimeError(f"{g}: LD file is for {set(ld.variation1)}")
    ld = ld.rename(columns={"variation2": "v"})[["v", "r2", "d_prime"]]
    # regional table for the figure: every variant in the window with its r2 to the loss-of-function variant
    R = G.merge(ld, on="v", how="left")
    R["r2"] = R.r2.fillna(0.0)
    R.loc[R.v == c["variant"], "r2"] = 1.0
    R[["v", "pos", "rsids", "nearest_genes", "af_alt", "beta", "sebeta", "z", "mlogp", "r2", "d_prime"]] \
        .sort_values("pos").to_csv(RES / f"regional_{g}.tsv", sep="\t", index=False)

    M = G[G.v != c["variant"]].merge(ld, on="v", how="inner").copy()
    M["sign"] = [sign_of_r(r2, pL, pX) for r2, pX in zip(M.r2, M.af_alt)]
    M["r"] = M.sign * np.sqrt(M.r2)
    M["z_cond"] = np.where(M.sign != 0, (zL - M.r * M.z) / np.sqrt(1 - M.r2.clip(upper=0.999)), np.nan)
    M["z_cond_rev"] = np.where(M.sign != 0, (M.z - M.r * zL) / np.sqrt(1 - M.r2.clip(upper=0.999)), np.nan)
    M["z_expected_L"] = M.r * M.z                     # z of L expected if X were the only cause
    M["z_expected_X"] = M.r * zL                      # z of X expected if L were the only cause
    M["in_locus"] = (M.pos >= c["locus_lo"]) & (M.pos <= c["locus_hi"])
    M = M.sort_values(["pos", "v"]).reset_index(drop=True)
    M[["v", "pos", "rsids", "nearest_genes", "af_alt", "beta", "sebeta", "z", "mlogp", "r2", "d_prime", "sign", "r",
       "z_cond", "z_cond_rev", "z_expected_L", "z_expected_X", "in_locus"]].to_csv(RES / f"conditional_all_{g}.tsv", sep="\t",
                                                                      index=False)
    det = M[M.sign != 0]
    print(f"== {g} {c['endpoint']}: z_L {zL:.2f}, AF {pL:.5f}; partners with statistics {len(M)}, "
          f"sign called for {len(det)}")
    strongest = det.loc[det.z.abs().idxmax()]
    best = det.loc[det.z_cond.abs().idxmin()]
    lead = G.loc[G.z.abs().idxmax()]
    lead_r2 = float(R.loc[R.v == lead.v, "r2"].iloc[0])
    for tag, X in (("strongest", strongest), ("best", best)):
        print(f"  {tag:9s} {X.v} {X.rsids} ({X.nearest_genes}) r2 {X.r2:.4f} D' {X.d_prime:.3f} AF {X.af_alt:.4f} "
              f"z {X.z:.2f} -> z(L|X) {X.z_cond:.2f}; expected z_L {X.z_expected_L:.2f}; reverse: expected |z_X| "
              f"{abs(X.z_expected_X):.2f} vs observed {abs(X.z):.2f}; z(X|L) {X.z_cond_rev:.2f}")
    print(f"  locus lead {lead.v} {lead.rsids} ({lead.nearest_genes}) z {lead.z:.2f}, r2 with L {lead_r2:.4f}")
    row = dict(gene=g, endpoint=c["endpoint"], variant=c["variant"], rsid=L.rsids, af=pL, z_L=zL, mlogp_L=L.mlogp,
               n_partners=len(M), n_sign_called=len(det),
               lead_v=lead.v, lead_rsid=lead.rsids, lead_gene=lead.nearest_genes, lead_z=lead.z, lead_r2=lead_r2)
    for tag, X in (("strongest", strongest), ("best", best)):
        row.update({f"{tag}_v": X.v, f"{tag}_rsid": X.rsids, f"{tag}_gene": X.nearest_genes, f"{tag}_af": X.af_alt,
                    f"{tag}_r2": X.r2, f"{tag}_dprime": X.d_prime, f"{tag}_z": X.z, f"{tag}_mlogp": X.mlogp,
                    f"{tag}_sign": int(X.sign), f"{tag}_zcond": X.z_cond, f"{tag}_zcond_rev": X.z_cond_rev, f"{tag}_pcond": 2 * norm.sf(abs(X.z_cond)),
                    f"{tag}_z_expected_L": X.z_expected_L, f"{tag}_absz_expected_X": abs(X.z_expected_X),
                    f"{tag}_in_locus": bool(X.in_locus)})
    # largest |z| of L that any single linked variant could produce on its own (unsigned bound)
    row["max_bound"] = float((np.sqrt(M.r2) * M.z.abs()).max())
    rows.append(row)
C = pd.DataFrame(rows)
C.to_csv(RES / "conditional.tsv", sep="\t", index=False)
for r in C.itertuples():
    for k in ("z_L", "af", "mlogp_L", "lead_z", "lead_r2", "max_bound", "n_partners", "n_sign_called"):
        num[f"{r.gene}_{k}"] = getattr(r, k)
    for tag in ("strongest", "best"):
        for k in ("r2", "dprime", "z", "af", "zcond", "zcond_rev", "pcond", "z_expected_L", "absz_expected_X", "mlogp"):
            num[f"{r.gene}_{tag}_{k}"] = getattr(r, f"{tag}_{k}")
        num[f"{r.gene}_{tag}_rsid"] = getattr(r, f"{tag}_rsid")
        num[f"{r.gene}_{tag}_variant"] = getattr(r, f"{tag}_v")
        # the panel r2 can exceed the largest r2 that the FinnGen allele frequencies allow for the called sign of r;
        # repeat the conditioning with r2 capped at that maximum
        pos, neg = maxr2(r.af, getattr(r, f"{tag}_af"))
        sgn = getattr(r, f"{tag}_sign")
        r2 = getattr(r, f"{tag}_r2")
        cap = pos if sgn > 0 else neg
        r2c = min(r2, cap)
        rc = sgn * np.sqrt(r2c)
        zX = getattr(r, f"{tag}_z")
        num[f"{r.gene}_{tag}_r2_max_gwas_af"] = cap
        num[f"{r.gene}_{tag}_r2_above_max"] = bool(r2 > cap)
        num[f"{r.gene}_{tag}_zcond_capped"] = (r.z_L - rc * zX) / np.sqrt(1 - r2c)
        num[f"{r.gene}_{tag}_z_expected_L_capped"] = rc * zX
        num[f"{r.gene}_{tag}_absz_expected_X_capped"] = abs(rc * r.z_L)

# named partners used in the text
named = {"C2": ["6:32445274:A:G"],                    # rs3135388, the usual tag of HLA-DRB1*15:01 (DR15)
         "PLEKHH2": ["2:43844649:G:A"],               # rs55726838, rare ABCG8 variant
         "VARS1": ["6:32447652:G:A"],                 # rs112457525, MHC lead of a lichen sclerosus meta-analysis
         "DHPS": ["19:12775554:G:C", "19:11107497:AACCCATC:A"]}   # HOOK2 variant; FH North Karelia LDLR deletion
for g, vs in named.items():
    A = pd.read_csv(RES / f"conditional_all_{g}.tsv", sep="\t")
    R = pd.read_csv(RES / f"regional_{g}.tsv", sep="\t")
    for v in vs:
        key = v.replace(":", "_")
        a = A[A.v == v]
        rr = R[R.v == v]
        if len(rr) != 1:
            raise RuntimeError(f"{g}: named variant {v} not in the summary statistics window")
        rr = rr.iloc[0]
        num[f"{g}_named_{key}_z"] = float(rr.z)
        num[f"{g}_named_{key}_af"] = float(rr.af_alt)
        num[f"{g}_named_{key}_mlogp"] = float(rr.mlogp)
        # a pair absent from the LD server output is missing, not unlinked: the server lists only partners with r2 of
        # at least 0.01 within the queried window, and it also omits partners in perfect linkage (r2 = 1)
        num[f"{g}_named_{key}_r2"] = float(a.r2.iloc[0]) if len(a) else float("nan")
        num[f"{g}_named_{key}_dprime"] = float(a.d_prime.iloc[0]) if len(a) else float("nan")
        if len(a):
            num[f"{g}_named_{key}_zcond"] = float(a.z_cond.iloc[0])
            num[f"{g}_named_{key}_zcond_rev"] = float(a.z_cond_rev.iloc[0])
            # the same conditioning with r2 capped at the largest value the FinnGen allele frequencies allow
            Lrow = C[C.gene == g].iloc[0]
            sgn = int(a.sign.iloc[0])
            if sgn != 0:
                pos, neg = maxr2(float(Lrow.af), float(rr.af_alt))
                cap = pos if sgn > 0 else neg
                r2c = min(float(a.r2.iloc[0]), cap)
                num[f"{g}_named_{key}_r2_max_gwas_af"] = cap
                num[f"{g}_named_{key}_zcond_capped"] = (float(Lrow.z_L) - sgn * np.sqrt(r2c) * float(rr.z)) / np.sqrt(1 - r2c)
        print(f"named {g} {v} {rr.rsids}: z {rr.z:.2f}, AF {rr.af_alt:.5f}, r2 {num[f'{g}_named_{key}_r2']}, "
              f"D' {num[f'{g}_named_{key}_dprime']}")

# ------------------------------------------------------------------ SuSiE fine-mapping
S = pd.read_csv(FG / "susie_K11_CHOLELITH.tsv", sep="\t", low_memory=False,
                usecols=["trait", "region", "v", "rsid", "position", "maf", "beta", "se", "p", "prob", "cs",
                         "low_purity", "lead_r2"])
c = CASES[0]
me = S[S.v == c["variant"]]
if len(me) != 1:
    raise RuntimeError(f"PLEKHH2 variant in SuSiE: {len(me)} rows")
me = me.iloc[0]
cs = S[S.cs > 0]
tops = cs.sort_values("prob", ascending=False).groupby(["region", "cs"], as_index=False).first()
tops["in_abcg5_8"] = (tops.position >= c["locus_lo"]) & (tops.position <= c["locus_hi"])
tops["size"] = cs.groupby(["region", "cs"]).size().values
tops = tops.sort_values(["region", "cs"])
tops.to_csv(RES / "susie_cholelith_cs.tsv", sep="\t", index=False)
# per-variant PIPs near PLEKHH2 and ABCG5/ABCG8 for the figure
S[(S.position >= 43_550_000) & (S.position <= 43_950_000)][["v", "position", "prob", "cs"]] \
    .sort_values(["position", "v"]).to_csv(RES / "susie_cholelith_window.tsv", sep="\t", index=False)
print(tops[["region", "cs", "v", "rsid", "prob", "p", "maf", "in_abcg5_8", "size"]].to_string(index=False))
reg = me.region
num["susie_PLEKHH2_pip"] = float(me.prob)
num["susie_PLEKHH2_cs"] = int(me.cs)
num["susie_region"] = reg
num["susie_n_cs_region"] = int((tops.region == reg).sum())
num["susie_n_cs_top_in_abcg5_8"] = int(((tops.region == reg) & tops.in_abcg5_8).sum())
pc = S[S.v == "2:43839108:G:C"].iloc[0]                       # ABCG8 p.Asp19His, rs11887534
num["susie_D19H_pip"], num["susie_D19H_cs"] = float(pc.prob), int(pc.cs)
w = S[S.v == "2:43872094:G:A"].iloc[0]                         # ABCG8 p.Trp361Ter, rs137852987
num["susie_W361X_pip"], num["susie_W361X_cs"] = float(w.prob), int(w.cs)
num["susie_min_cs_top_pip"] = float(tops[tops.region == reg].prob.min())
# rank of the PLEKHH2 variant by single-variant P among variants within 250 kb (context)
for ep, gene in (("T1D", "C2"), ("L12_LICHENSCLERATROPH", "VARS1")):
    f = FG / f"susie_{ep}_mhc.tsv"
    n = sum(1 for _ in open(f)) - 1
    num[f"susie_{gene}_mhc_rows"] = n
    print(f"SuSiE rows in the MHC for {ep}: {n}")
SF = pd.read_csv(FG / "susie_E4_FH.tsv", sep="\t", low_memory=False,
                 usecols=["region", "v", "position", "prob", "cs", "low_purity", "lead_r2"])
d = SF[SF.v == "19:12676016:C:T"].iloc[0]
num["susie_DHPS_pip"], num["susie_DHPS_cs"] = float(d.prob), int(d.cs)
num["susie_DHPS_cs_low_purity"] = int(SF[(SF.region == d.region) & (SF.cs == d.cs)].low_purity.iloc[0])
print(f"DHPS SuSiE PIP {d.prob:.3f} CS {d.cs} low purity {num['susie_DHPS_cs_low_purity']}")
write_json(num, RES / "numbers_02.json")
print(C.T.to_string())
