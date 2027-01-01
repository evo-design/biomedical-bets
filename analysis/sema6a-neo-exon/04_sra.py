#!/usr/bin/env python3
"""Independent libraries outside TCGA and GTEx: SEMA6A cassette usage in the Snaptron SRA human compilation (srav3h).

Libraries are assigned to classes by regular expressions on the study title, sample attributes, sample title,
experiment title and sample description (lower case). Usage = J1 / (J1 + S) in libraries with J1 + S >= 20.
Writes results/sra_classes.tsv, results/sra_by_study.tsv, results/sra_informative.tsv.gz and results/sra.json.
Reads the 1.1 GB sample table, so it runs inside the SLURM step (about 4 GB of memory).
Set SRA_NROWS to read only the first rows of the sample table (code test)."""
import os

import numpy as np
import pandas as pd

from sema import J, MIN_LOCAL, RES, SNAP, dump, junction_counts, read_region, write_tsv

CLASSES = {
    "peripheral_nerve": r"(?:sural nerve|sciatic nerve|tibial nerve|peripheral nerve|nerve biops|vagus nerve|human nerve|nerve tissue|nerve segment)",
    "DRG": r"(?:dorsal root gangli|\bdrg\b|trigeminal gangli)",
    "schwann": r"schwann",
    "spinal_cord": r"spinal cord",
    "melanoma": r"melanoma",
    "melanocyte": r"melanocyte",
}
PROJECTS = {"SRP149781": "adult DRG", "SRP125441": "DRG-labelled study listed as iPSC", "SRP113004": "adult trigeminal ganglia",
            "SRP082143": "Schwann-cell models", "ERP016243": "fetal spinal cord", "ERP108322": "spinal cord progenitors in vitro"}
TXT = ["study_title", "sample_attributes", "sample_title", "experiment_title", "sample_description"]

reg = read_region("srav3h")
cnt = {k: junction_counts(reg, *J[k]) for k in ("J1", "J2", "S")}
nrows = int(os.environ["SRA_NROWS"]) if os.environ.get("SRA_NROWS") else None
md = pd.read_csv(SNAP / "srav3h_samples.tsv", sep="\t", quoting=3, dtype=str, nrows=nrows,
                 usecols=["rail_id", "external_id", "study", "library_strategy", "library_source", *TXT])
md["rail_id"] = md.rail_id.astype(int)
md = md.set_index("rail_id").sort_index()
n_lib_total = len(md)
for k, c in cnt.items():
    if nrows is None and (~c.index.isin(md.index)).any():
        raise SystemExit(f"srav3h {k}: rail_ids missing from the sample table")
    md[k] = c.reindex(md.index, fill_value=0.0)
md["local"] = md.J1 + md.S
md["usage"] = np.where(md.local >= MIN_LOCAL, md.J1 / md.local.where(md.local > 0, 1), np.nan)
txt = md[TXT].fillna("").agg(" | ".join, axis=1).str.lower()
masks = {k: txt.str.contains(p, regex=True) for k, p in CLASSES.items()}
masks["melanocyte_no_melanoma_text"] = masks["melanocyte"] & ~masks["melanoma"]

rows, per, inf_rows = [], [], []
for k, m in masks.items():
    z = md[m]
    u = z.usage.dropna()
    rows.append(dict(cls=k, n_lib=len(z), n_studies=z.study.nunique(), n_inf=len(u),
                     studies_inf=z.loc[u.index].study.nunique(),
                     usage_median=u.median() if len(u) else np.nan, usage_q25=u.quantile(0.25) if len(u) else np.nan,
                     usage_q75=u.quantile(0.75) if len(u) else np.nan, n_J1_ge2=int((z.J1 >= 2).sum())))
    if len(u):
        zi = z.loc[u.index]
        inf_rows.append(zi.assign(cls=k)[["cls", "study", "external_id", "J1", "J2", "S", "usage"]].reset_index())
        g = zi.groupby("study").agg(n=("usage", "size"), usage_median=("usage", "median"), J1=("J1", "sum"),
                                    J2=("J2", "sum"), S=("S", "sum"), local_median=("local", "median"),
                                    title=("study_title", "first"))
        per.append(g.reset_index().assign(cls=k))
C = pd.DataFrame(rows)
S = pd.concat(per).sort_values(["cls", "n", "study"], ascending=[True, False, True]).reset_index(drop=True)
S["title"] = S.title.str.slice(0, 120)
I = pd.concat(inf_rows).sort_values(["cls", "rail_id"]).reset_index(drop=True)
write_tsv(C, "sra_classes.tsv")
write_tsv(S[["cls", "study", "n", "usage_median", "J1", "J2", "S", "local_median", "title"]], "sra_by_study.tsv")
write_tsv(I, "sra_informative.tsv.gz", gz=True)

proj = {}
for p, lab in PROJECTS.items():
    z = md[(md.study == p)]
    u = z.usage.dropna()
    proj[p] = dict(label=lab, n_lib=len(z), n_inf=len(u), usage_median=u.median() if len(u) else np.nan,
                   local_min=float(z.loc[u.index].local.min()) if len(u) else np.nan,
                   local_max=float(z.loc[u.index].local.max()) if len(u) else np.nan,
                   classes=sorted(k for k, m in masks.items() if m[z.index].any()) if len(z) else [])
    # the same values restricted to the libraries of each class the project falls in (as drawn in Fig. 2D)
    proj[p]["by_class"] = {}
    for k in proj[p]["classes"]:
        zk = z[masks[k][z.index]]
        uk = zk.usage.dropna()
        proj[p]["by_class"][k] = dict(n_lib=len(zk), n_inf=len(uk), usage_median=uk.median() if len(uk) else np.nan)
pn = I[I.cls == "peripheral_nerve"]
out = dict(n_lib_total=n_lib_total, classes={r.cls: r._asdict() for r in C.itertuples(index=False)}, projects=proj,
           peripheral_nerve_usages=sorted(pn.usage.round(4).tolist()), peripheral_nerve_studies=int(pn.study.nunique()),
           annotation={k: dict(motif=f"{r.left_motif}/{r.right_motif}", samples=int(r.samples_count))
                       for k, r in ((k, reg[(reg.start == J[k][0]) & (reg.end == J[k][1])].iloc[0]) for k in ("J1", "J2", "S"))})
dump(out, RES / "sra.json")
print(C.to_string())
print(pd.DataFrame(proj).T.to_string())
for k in ["DRG", "schwann", "spinal_cord", "peripheral_nerve"]:
    print("==", k)
    print(S[S.cls == k].head(12)[["study", "n", "usage_median", "local_median", "title"]].to_string())
