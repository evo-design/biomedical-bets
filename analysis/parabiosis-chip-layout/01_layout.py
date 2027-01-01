"""Chip layout of GSE224361 liver arrays, read from the IDAT file names in the GEO series matrix, and a check that
each processed-beta column (named by Sentrix ID) carries the values of the GSM that the IDAT names assign to it."""
import json
import re

import numpy as np
import pandas as pd

from common import LONG, P_BETA, RES, SHORT, array_samples

meta, table = array_samples()
beta = pd.read_csv(P_BETA, index_col=0).set_index("CGid")
beta = beta[[c for c in beta.columns if re.fullmatch(r"X\d+_R\d{2}C\d{2}", c)]]
beta.columns = [c[1:] for c in beta.columns]
tab = pd.DataFrame(table[1:], columns=[h.strip('"') for h in table[0]]).set_index("ID_REF")
tab.index = tab.index.str.strip('"')
tab = tab.apply(pd.to_numeric, errors="coerce")
common = tab.index.intersection(beta.index)
tb, bb = tab.loc[common], beta.loc[common]
ok = tb.notna().all(axis=1) & bb.notna().all(axis=1)
tb, bb = tb[ok], bb[ok]
tz = (tb - tb.mean()) / tb.std()
bz = (bb - bb.mean()) / bb.std()
C = (tz.T.values @ bz.values) / (len(tb) - 1)
best = dict(zip(tb.columns, bb.columns[np.argmax(C, axis=1)]))
best_r = dict(zip(tb.columns, C.max(axis=1)))
meta["sentrix_by_values"] = meta.gsm.map(best)
meta["best_r"] = meta.gsm.map(best_r)

liver = meta[meta.tissue == "Liver"].copy()
lt = liver[liver.group.isin(LONG)]
label = {}
for g, L in [("OldHet", "A"), ("OldIso", "B"), ("YoungHet", "C"), ("YoungIso", "D")]:
    label.setdefault(lt[lt.group == g].chip.mode()[0], L)
for i, ch in enumerate(sorted(set(liver.chip) - set(label))):
    label[ch] = "EFGH"[i]
liver["chip_label"] = liver.chip.map(label)
ct = pd.crosstab(liver.group, liver.chip_label).reindex(LONG + SHORT).fillna(0).astype(int)
print(ct.to_string())
liver.sort_values(["group", "mouse"]).to_csv(RES / "liver_arrays.tsv", sep="\t", index=False)
ct.to_csv(RES / "liver_group_by_chip.tsv", sep="\t")


def shared(a, b):
    return len(set(liver[liver.group == a].chip) & set(liver[liver.group == b].chip))


out = {"n_samples": len(meta), "n_liver": len(liver), "n_long": len(lt), "n_short": int(liver.group.isin(SHORT).sum()),
       "tissues": meta.tissue.value_counts().to_dict(), "n_chips_liver": int(liver.chip.nunique()),
       "beta_columns": int(beta.shape[1]), "sentrix_in_beta": int(meta.sentrix.isin(beta.columns).sum()),
       "values_match_idat": int((meta.sentrix == meta.sentrix_by_values).sum()),
       "min_best_r": float(meta.best_r.min()), "cpgs_compared": int(len(tb)),
       "crosstab": ct.to_dict(orient="index"), "chip_labels": {v: k for k, v in label.items()},
       "shared_chips": {f"{a}|{b}": shared(a, b) for a, b in [("OldHet", "OldIso"), ("YoungHet", "YoungIso"),
                        ("OldHetRec", "OldIsoRec"), ("YoungHetRec", "YoungIsoRec"), ("ST_OldHet", "ST_OldIso")]},
       "chron_months": (liver.groupby("group").chron_years.first() * 12).round(2).to_dict(),
       "short_chips": int(liver[liver.group.isin(SHORT)].chip.nunique())}
json.dump(out, open(RES / "layout.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in out.items() if k not in ("crosstab",)}, indent=1))
