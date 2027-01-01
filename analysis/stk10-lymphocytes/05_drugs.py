"""Approved kinase inhibitors that bind STK10 in two public profiling studies (ChEMBL STK10, CHEMBL3981).

Davis et al. 2011 (CHEMBL1908390): binding constants for the LOK kinase domain (competition binding).
Klaeger et al. 2017 (CHEMBL3991601): apparent binding constants from kinobead competition in cell lysate.
Approved = ChEMBL maximum phase 4. Output: results/drugs_stk10.tsv and results/drugs_stk10.json.
"""
import json

import pandas as pd

from common import DL, RES, dump

mol = pd.DataFrame(json.load(open(DL / "chembl" / "molecules.json")))
mol["max_phase"] = pd.to_numeric(mol.max_phase, errors="coerce")
rows = []
for doc, study in [("CHEMBL1908390", "davis2011"), ("CHEMBL3991601", "klaeger2017")]:
    a = pd.DataFrame(json.load(open(DL / "chembl" / f"act_{doc}.json")))
    a = a[(a.standard_type == "Kd") & (a.standard_units == "nM")]
    a["kd_nM"] = pd.to_numeric(a.standard_value)
    a["study"] = study
    rows.append(a[["molecule_chembl_id", "study", "standard_relation", "kd_nM"]])
act = pd.concat(rows).merge(mol, on="molecule_chembl_id", how="left")
# One value per molecule and study: the lowest measured constant (exact values before censored ones).
act["censored"] = act.standard_relation != "="
act = act.sort_values(["molecule_chembl_id", "study", "censored", "kd_nM"]).drop_duplicates(["molecule_chembl_id", "study"])
wide = act.pivot(index=["molecule_chembl_id", "pref_name", "max_phase"], columns="study", values=["kd_nM", "censored"])
wide.columns = [f"{a}_{b}" for a, b in wide.columns]
wide = wide.reset_index().sort_values(["kd_nM_davis2011", "pref_name"], na_position="last")
wide.to_csv(RES / "drugs_stk10.tsv", sep="\t", index=False)
appr = wide[wide.max_phase == 4]
strong = appr[(appr.kd_nM_davis2011 <= 100) & (appr.censored_davis2011 == False)]  # noqa: E712
kl = appr[appr.kd_nM_klaeger2017.notna()]
kl_strong = kl[(kl.kd_nM_klaeger2017 <= 100) & (kl.censored_klaeger2017 == False)]  # noqa: E712
kl_min = kl[kl.censored_klaeger2017 == False].sort_values("kd_nM_klaeger2017").iloc[0]  # noqa: E712
out = dict(
    n_approved_davis=int(appr.kd_nM_davis2011.notna().sum()),
    davis_strong=[dict(name=r.pref_name.lower(), kd_davis=float(r.kd_nM_davis2011),
                       kd_klaeger=None if pd.isna(r.kd_nM_klaeger2017) else float(r.kd_nM_klaeger2017),
                       klaeger_censored=None if pd.isna(r.censored_klaeger2017) else bool(r.censored_klaeger2017))
                  for r in strong.itertuples()],
    n_davis_strong=int(len(strong)),
    n_approved_klaeger=int(len(kl)),
    n_approved_both=int((appr.kd_nM_davis2011.notna() & appr.kd_nM_klaeger2017.notna()).sum()),
    n_klaeger_strong=int(len(kl_strong)),
    klaeger_lowest=dict(name=kl_min.pref_name.lower(), kd=float(kl_min.kd_nM_klaeger2017)),
)
dump(out, "drugs_stk10.json")
print(json.dumps(out, indent=1), flush=True)
