"""Collect the numbers shown on the page into numbers.json (reads results/ only)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"

s = pd.read_csv(R / "summary.tsv", sep="\t", index_col=0)["value"]
s = {k: (int(v) if float(v).is_integer() else round(float(v), 6)) for k, v in s.items()}
m = pd.read_csv(R / "markers.tsv", sep="\t").set_index("gene")
genes = {}
for g, r in m.iterrows():
    genes[g] = dict(
        transient_up=int(r.tr_up), transient_down=int(s["n_pairs"] - r.tr_up), transient_mean=round(float(r.tr_mean), 2),
        failed_up=int(r.fail_up), failed_down=int(s["n_pairs"] - r.fail_up), failed_mean=round(float(r.fail_mean), 2),
        tf_up=int(r.tf_up), tf_down=int(s["n_pairs"] - r.tf_up), tf_mean=round(float(r.tf_mean), 2),
        tf_p=float(f"{r.tf_wilcoxon_p:.2g}"),
        inter_up=int(r.inter_up), inter_down=int(s["n_intermediate_pairs"] - r.inter_up), inter_mean=round(float(r.inter_mean), 2),
        sen_models_up=int(r.sen_models_up),
        fold_transient=round(2 ** float(r.tr_mean), 2), fold_tf=round(2 ** float(r.tf_mean), 2))
sm = pd.read_csv(R / "senescence_markers.tsv", sep="\t")
sen = {g: dict(up=int((d.log2fc > 0).sum()), down=int((d.log2fc < 0).sum()), over_2fold=int((d.log2fc > 1).sum()),
               under_half=int((d.log2fc < -1).sum()))
       for g, d in sm.groupby("gene")}
p53 = m[m.group == "p53"]
days = pd.read_csv(R / "rho_by_day.tsv", sep="\t")
out = {
    "summary": s,
    "rho": dict(transient=round(s["rho_transient"], 2), failed=round(s["rho_failed"], 2),
                transient_vs_failed=round(s["rho_transient_vs_failed"], 2), intermediate=round(s["rho_intermediate"], 2),
                pairs_median=round(s["rho_pairs_median"], 2), genes=s["rho_genes"],
                day_min=round(float(days.rho.min()), 2), day_max=round(float(days.rho.max()), 2)),
    "rejuv": dict(transient=round(s["rejuv_transient"], 3), failed=round(s["rejuv_failed"], 3),
                  retained_strict_pct=round(100 * s["rejuv_retained_strict"]),
                  retained_loose_pct=round(100 * s["rejuv_retained_loose"]),
                  ratio=round(s["rejuv_transient"] / s["rejuv_failed"], 1)),
    "genes": genes,
    "sen_models": sen,
    "p53_targets": dict(n=len(p53), transient_up_majority=int((p53.tr_up >= 10).sum()),
                        tf_up_majority=int((p53.tf_up >= 9).sum())),
}
# the 13 sets are unevenly spread over the three donors: set counts and per-donor means of the two lead genes
ps = pd.read_csv(R / "pair_samples.tsv", sep="\t")
pr = pd.read_csv(R / "pairs.tsv", sep="\t").merge(ps[["pair", "donor"]], on="pair", how="left", validate="many_to_one")
if pr.donor.isna().any():
    raise SystemExit("pairs.tsv has sets missing from pair_samples.tsv")
pr["tf"] = pr.transient - pr.failed
by = {}
for g in ("CDKN1A", "GDF15"):
    d = pr[pr.gene == g].groupby("donor")
    by[g] = {k: {dn: round(float(v), 2) for dn, v in d[k].mean().items()} for k in ("transient", "tf")}
    by[g].update({f"{k}_min": min(by[g][k].values()) for k in ("transient", "tf")})
    by[g].update({f"{k}_max": max(by[g][k].values()) for k in ("transient", "tf")})
# per-donor means of the proliferation genes in reprogrammed cells (the donor with two sets differs)
prolif = {}
for g in ("MKI67", "TOP2A", "CCNB1", "LMNB1"):
    m = pr[pr.gene == g].groupby("donor").transient.mean()
    prolif[g] = {dn: round(float(v), 2) for dn, v in m.items()}
    prolif[g]["n_donors_down"] = int((m < 0).sum())
out["donors"] = dict(n_sets=ps.donor.value_counts().sort_index().to_dict(), genes=by, prolif_transient=prolif)
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print("wrote numbers.json")
