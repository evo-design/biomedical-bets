"""Collect every number shown on the page into numbers.json (values rounded as displayed are computed here)."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES  # noqa: E402


def sig(x, n=2):
    """p value rounded to n significant figures, as displayed."""
    if x == 0:
        return 0.0
    return float(f"{x:.{n - 1}e}")


def r(x, d):
    return float(round(float(x), d))


def main():
    P = pd.read_csv(RES / "cohort_panel.tsv", sep="\t")
    S = pd.read_csv(RES / "clsa_scan.tsv", sep="\t")
    L = pd.read_csv(RES / "leads.tsv", sep="\t")
    gene = json.load(open(RES / "gene.json"))
    out = {}

    # every cohort look-up, rounded as displayed
    panel = {}
    for x in P.itertuples():
        key = f"{x.trait} | {x.sample_set}"
        panel[key] = dict(acc=x.acc, marker=x.marker, z=r(x.z, 1), z2=r(x.z, 2), beta=r(x.beta, 3), se=r(x.se, 4),
                          p=sig(x.p), p3=sig(x.p, 3), n=None if pd.isna(x.n) else int(x.n),
                          raise_freq=None if pd.isna(x.raise_freq) else r(x.raise_freq, 2),
                          r2_with_anchor=None if pd.isna(x.r2_with_anchor) else r(x.r2_with_anchor, 3))
    out["panel"] = panel

    # HMTB: per cohort, plus variance explained (z^2 / (z^2 + n)) where n is known
    h = P[P.trait == "HMTB"]
    out["hmtb"] = dict(n_sets=int(len(h)), n_sets_positive=int((h.z > 0).sum()),
                       n_sets_gw=int(((h.z > 0) & (h.p < 5e-8)).sum()))
    clsa = h[h.sample_set == "CLSA plasma"].iloc[0]
    # catalog sample size of the CLSA HMTB study (the file has no per-variant n), as recorded in the cohort panel
    n_clsa = int(clsa.catalog_sample.split()[0].replace(",", ""))
    out["hmtb"]["clsa_n"] = n_clsa
    out["hmtb"]["clsa_var_explained_pct"] = r(100 * clsa.z ** 2 / (clsa.z ** 2 + n_clsa), 1)
    out["hmtb"]["clsa_raise_freq"] = r(clsa.raise_freq, 2)
    # Knight ADRC plasma: African against European ancestry, difference of the per-allele effects (two-sided z test)
    eur = h[h.sample_set == "Knight plasma EUR"].iloc[0]
    afr = h[h.sample_set == "Knight plasma AFR"].iloc[0]
    zd = (eur.beta - afr.beta) / np.sqrt(eur.se ** 2 + afr.se ** 2)
    out["hmtb"]["knight_eur_minus_afr"] = dict(z=r(zd, 2), p=sig(2 * norm.sf(abs(zd))),
                                               afr_over_eur_pct=r(100 * afr.beta / eur.beta, 0))

    # imidazole lactate, alpha-ketoglutaramate, kynurenate, methionine summaries
    def summ(trait):
        t = P[P.trait == trait]
        return dict(n=int(len(t)), n_pos=int((t.z > 0).sum()), n_neg=int((t.z < 0).sum()),
                    n_p05=int((t.p < 0.05).sum()), max_abs_z=r(t.z.abs().max(), 1),
                    min_z=r(t.z.min(), 1), max_z=r(t.z.max(), 1))
    out["traits"] = {t: summ(t) for t in ["HMTB", "imidazole lactate", "alpha-ketoglutaramate", "kynurenate",
                                          "methionine", "KYAT3 protein"]}

    # CLSA scan
    S = S[S.present].copy()
    n = len(S)
    bonf = 0.05 / n
    hits = S[S.p < bonf].sort_values("p")
    named = S[S.named]
    out["scan"] = dict(n_studies=int(n), n_named=int(named.shape[0]), n_unknown=int((~S.named).sum()),
                       bonferroni=sig(bonf), n_hits=int(len(hits)),
                       hits=[dict(trait=t, z=r(z, 1), p=sig(p)) for t, z, p in zip(hits.trait, hits.z, hits.p)])
    rest = S[S.p >= bonf]
    out["scan"]["rest_min_z"] = r(rest.z.min(), 2)
    out["scan"]["rest_max_z"] = r(rest.z.max(), 2)
    out["scan"]["n_rest"] = int(len(rest))
    out["scan"]["n_abs_z_gt3"] = int((S.z.abs() > 3).sum())
    out["scan"]["n_gw"] = int((S.p < 5e-8).sum())   # genome-wide significance
    # named comparison 2-hydroxy acids and kynurenine-pathway members in CLSA (z per HMTB-raising allele)
    show = ["Phenyllactate (pla)", "Indolelactate", "3-(4-hydroxyphenyl)lactate", "Alpha-hydroxyisovalerate",
            "2-hydroxy-3-methylvalerate", "Kynurenine", "Kynurenate", "Xanthurenate", "Histidine", "Glutamine",
            "Imidazole propionate", "5-methylthioadenosine (mta)", "Methionine sulfoxide", "N-acetylmethionine",
            "Methionine", "Alpha-ketoglutaramate", "Imidazole lactate", "2-hydroxy-4-(methylthio)butanoic acid",
            "X-23639"]
    tr = {t.lower(): t for t in S.trait}
    out["scan"]["named"] = {}
    for t in show:
        key = tr.get(t.lower() + " levels")
        if key is None:
            raise RuntimeError(f"CLSA trait not found: {t}")
        x = S[S.trait == key].iloc[0]
        out["scan"]["named"][t] = dict(z=r(x.z, 1), z2=r(x.z, 2), p=sig(x.p))
    two_hydroxy = ["Phenyllactate (pla)", "Indolelactate", "3-(4-hydroxyphenyl)lactate", "Alpha-hydroxyisovalerate",
                   "2-hydroxy-3-methylvalerate"]
    out["scan"]["other_2hydroxy_max_abs_z"] = r(max(abs(out["scan"]["named"][t]["z2"]) for t in two_hydroxy), 1)

    # leads of the window studies
    out["leads"] = {f"{x.trait} | {x.sample_set}": dict(rsid=x.lead_rsid, pos=int(x.lead_pos), p=sig(x.lead_p),
                                                         r2=None if pd.isna(x.r2_with_anchor) else r(x.r2_with_anchor, 2))
                    for x in L.itertuples()}

    # genes
    g = gene["gtex"]
    out["gtex"] = dict(n_tissues=g["n_tissues_kyat3"], n_neg=g["n_neg"], n_pos=g["n_pos"],
                       nes_min=r(g["nes_raise_min"], 2), nes_max=r(g["nes_raise_max"], 2),
                       nes_median=r(g["nes_raise_median"], 2), other_genes=g["other_genes"], n_other=g["n_other"],
                       liver_or_kidney=g["liver_kidney"])
    e = gene["eqtlgen"]
    out["eqtlgen"] = dict(anchor_z=r(e["anchor_z"], 1), n=e["anchor_n"], min_z=r(e["min_z"], 1), max_z=r(e["max_z"], 1),
                          n_markers=e["n_markers"], all_negative=e["all_negative"])
    out["protein"] = {x["sample_set"]: dict(study=x["study"], marker=x["marker"], z=r(x["z"], 1), p=sig(x["p"]),
                                            n=x["n"]) for x in gene["protein"]}
    ld = gene["ld"]
    out["ld"] = dict(n_partners=ld["n_partners"], n_haplotype=ld["n_haplotype"], no_vep=ld["no_vep"],
                     n_variants=ld["n_variants"], span_kb=r(ld["span_kb"], 1), n_in_kyat3=ld["n_in_kyat3"],
                     n_protein_altering=ld["n_protein_altering"], synonymous=ld["synonymous"],
                     genes=ld["genes_touched"], r2_markers={k: r(v, 2) for k, v in ld["r2_markers"].items()})
    json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True)[:6000])


if __name__ == "__main__":
    main()
