"""Step 2: collect every number shown on the page into numbers.json (from results/ only)."""
import json

import pandas as pd

from common import HERE, RES

rd = lambda n: pd.read_csv(RES / n, sep="\t")  # noqa: E731
num = {}
b = rd("gckd_burden.tsv").iloc[0]
num["gckd_burden"] = dict(beta=b.beta, se=b.se, p=b.p, n_variants=int(b.n_variants), cmac=int(b.cmac), n=int(b.n))
v = pd.read_csv(RES / "gckd_variants.tsv", sep="\t", dtype={"mac": str})
num["gckd_variants"] = {f"{r.aa}{r.protein_pos}": dict(beta=r.beta, se=r.se, p=r.p, mac=r.mac, delta_p=r.delta_p,
                                                      revel=r.revel, cadd=r.cadd) for r in v.itertuples()}
g = v[v.rsid == "rs6689014"].iloc[0]
t = v[v.rsid == "rs140408744"].iloc[0]
num["gckd_counts"] = dict(n_mac_below_3=int((v.mac == "<3").sum()), n_variants=len(v),
                          burden_p_without_gly272arg=g.delta_p + b.p, burden_p_without_tyr48cys=t.delta_p + b.p,
                          other_variant_max_delta_p=float(v[v.rsid != "rs6689014"].delta_p.max()))
e = rd("gckd_egfr.tsv")
num["gckd_egfr"] = {r.stratum: dict(n=int(r.n), beta=r.beta, se=r.se, p=r.p, n_variants=int(r.n_variants))
                    for r in e.itertuples()}
num["gckd_egfr_comparison"] = dict(z=float(e.comparison_z[0]), p=float(e.comparison_p[0]))
w = rd("bomba_window.tsv").iloc[0]
num["bomba"] = dict(beta=w.beta, p=w.p, n_variants=int(w.n_variants), start37=int(w.start37), end37=int(w.end37),
                    lead_pos37=int(w.lead_pos37), lead_in_window=bool(w.lead_in_window))
c = rd("cohort_effects.tsv")
num["cohorts"] = {r.dataset: dict(beta=r.beta, se=r.se, p=r.p, lo=r.lo, hi=r.hi, eaf=r.eaf, n=r.n, mac=r.mac)
                  for r in c.itertuples()}
num["generisk_pi_16_0_18_2"] = dict(beta=float(c.generisk_pi160_182_beta[0]), p=float(c.generisk_pi160_182_p[0]))
m = rd("metsim_target.tsv").iloc[0]
num["metsim"] = dict(n_phenos=int(m.n_phenos), beta=m.beta, se=m.se, p=m.p, n=int(m.n))
p = rd("clsa_profile.tsv")
num["clsa_profile"] = {f"{r.variant}|{r.lipid}": dict(beta=r.beta, se=r.se, p=r.p, eaf=r.eaf, contrast_p=r.contrast_p)
                       for r in p.itertuples()}
lead = p[(p.variant == "rs6689014") & (p.lipid != "PI 18:0/18:2")]
clsa_eaf = float(c.set_index("dataset").at["CLSA", "eaf"])
num["display"] = {
    "clsa_n_contrasts": int(len(lead)),
    "clsa_min_contrast_p": float(lead.contrast_p.min()),
    "clsa_min_contrast_p_bonf": float(min(1.0, lead.contrast_p.min() * len(lead))),
    "clsa_min_contrast_p_indep": float(lead.contrast_p_indep.min()),
    "clsa_min_contrast_p_indep_bonf": float(min(1.0, lead.contrast_p_indep.min() * len(lead))),
    "clsa_min_contrast_indep_lipid": str(lead.sort_values("contrast_p_indep").lipid.iloc[0]),
    "clsa_n_contrasts_indep_bonf_lt05": int((lead.contrast_p_indep * len(lead) < 0.05).sum()),
    "clsa_n_lipids": int(len(lead) + 1),
    "carrier_pct_clsa": round(100 * (1 - (1 - clsa_eaf) ** 2), 1),
    "eaf_pct_gckd": round(100 * float(c.set_index("dataset").at["GCKD", "eaf"]), 1),
    "generisk_allele_copies": round(float(c.set_index("dataset").at["GeneRISK", "mac"])),
    "n_replication_significant": int(((c.role == "replication") & (c.p < 0.05)).sum()),
    "n_replication_positive": int(((c.role == "replication") & (c.beta > 0)).sum()),
}
json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(num["display"], indent=1))
print(json.dumps(num["gckd_counts"], indent=1))
