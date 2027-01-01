#!/usr/bin/env python3
"""Two exploratory context analyses.

1. Plasma PTH (UK Biobank Olink) at the other serum calcium leads of Pan-UKBB: how often does a calcium-raising
   allele also raise PTH, and where does the 1p32 lead rank? Leads in chr1:48.5-54.0 Mb (GRCh37) are set aside.
2. FinnGen R12 phenome-wide association of the lead (PheWeb API): which endpoints reach p < 1e-5.

Writes results/pth_at_calcium_leads.tsv, results/finngen_phewas.tsv and results/context.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "parathyroid-1p32"
R = A / "results"
LEAD_ID = "1:51581471:C:T"


def pth_at_leads():
    L = pd.read_csv(R / "calcium_leads.tsv", sep="\t", dtype={"chr": str})
    P = pd.read_csv(R / "pth_at_positions.tsv", sep="\t", dtype={"chromosome": str})
    rows = []
    for r in L.itertuples(index=False):
        hit = P[(P.chromosome == r.chr) & (P.base_pair_location == r.pos)]
        m = None
        for h in hit.itertuples(index=False):
            if (h.effect_allele, h.other_allele) == (r.alt, r.ref):
                m = (h.beta, h.standard_error, h.p_value)
            elif (h.effect_allele, h.other_allele) == (r.ref, r.alt):
                m = (-h.beta, h.standard_error, h.p_value)
        s = 1 if r.beta_EUR > 0 else -1          # orient to the calcium-raising allele
        rec = {"id": r.id, "chr": r.chr, "pos37": r.pos, "calcium_beta_up": abs(r.beta_EUR),
               "calcium_mlogp": r.neglog10_pval_EUR, "matched": m is not None}
        if m is not None:
            rec.update({"pth_beta": s * m[0], "pth_se": m[1], "pth_p": m[2], "pth_z": s * m[0] / m[1]})
        rows.append(rec)
    T = pd.DataFrame(rows)
    T["region_1p32"] = (T.chr == "1") & T.pos37.between(48_500_000, 54_000_000)
    T.to_csv(R / "pth_at_calcium_leads.tsv", sep="\t", index=False, float_format="%.6g")
    ok = T[T.matched]
    other = ok[~ok.region_1p32]
    lead = ok[ok.id == LEAD_ID].iloc[0]
    # rank of the lead by PTH z among the lead itself and all other (non-1p32) calcium leads
    pool = pd.concat([other, ok[ok.id == LEAD_ID]])
    rank = int((pool.pth_z > lead.pth_z).sum() + 1)
    return {
        "n_calcium_leads": int(len(T)), "n_matched": int(len(ok)), "n_other": int(len(other)),
        "n_1p32_leads": int(T.region_1p32.sum()),
        "other_codirectional": int((other.pth_z > 0).sum()),
        "other_codirectional_frac": float((other.pth_z > 0).mean()),
        "other_codirectional_p05": int(((other.pth_z > 0) & (other.pth_p < 0.05)).sum()),
        "other_opposite_p05": int(((other.pth_z < 0) & (other.pth_p < 0.05)).sum()),
        "lead_rank_by_pth_z": rank, "rank_pool": int(len(pool)),
        "lead_rank_top_pct": 100 * rank / len(pool),
        "lead_pth_per_calcium": float(lead.pth_beta / lead.calcium_beta_up),
        "other_median_pth_per_calcium": float(np.median(other.pth_beta / other.calcium_beta_up)),
    }


def phewas():
    j = json.load(open(D / "finngen_api" / "variant_1-51115799-C-T.json"))
    P = pd.DataFrame(j["results"])[["phenocode", "phenostring", "category", "beta", "sebeta", "pval", "mlogp", "n_case"]]
    P = P.sort_values(["pval", "phenocode"]).reset_index(drop=True)
    P.to_csv(R / "finngen_phewas.tsv", sep="\t", index=False, float_format="%.6g")
    sig = P[P.pval < 1e-5]
    nxt = P[P.pval >= 1e-5].iloc[0]
    return {"n_endpoints": int(len(P)), "n_with_value": int(P.pval.notna().sum()), "max_reported_p": float(P.pval.max()),
            "n_p_1e5": int(len(sig)), "endpoints_p_1e5": sig.phenocode.tolist(),
            "next_endpoint": nxt.phenocode, "next_p": float(nxt.pval)}


def main():
    C = {"pth_at_calcium_leads": pth_at_leads(), "finngen_phewas": phewas()}
    json.dump(C, open(R / "context.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(C, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
