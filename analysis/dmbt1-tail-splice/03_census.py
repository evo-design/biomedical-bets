"""Junction census: tail reads against incoming reads in intestinal runs of each compilation.

A run is intestinal when its sample text (SRA attributes, titles, descriptions) mentions the colon, rectum, small
intestine, gut, crypts or intestinal organoids; GTEx runs by tissue (colon, small intestine); TCGA runs by project
(COAD, READ); ENCODE runs by biosample term. Writes results/census_summary.tsv, results/runs_<comp>.tsv.gz (flagged
runs) and results/srav3h_intestinal_studies.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import COMPS, D, MIN_INCOMING, RES

TISSUE = re.compile(r"\bcolon\b|colonic|colonoid|rectum|rectal|intestin|\bileum\b|ileal|jejun|duoden|caecum|cecum|"
                    r"cecal|caecal|\bgut\b|\bcrypts?\b|colorectal|enteroid", re.I)


def text(m, cols):
    return m[cols].fillna("").astype(str).agg(" ".join, axis=1)


def flags(comp, m):
    """Return (intestinal flag, study id) for each metadata row."""
    if comp in ("srav3h", "srav1m"):
        t = text(m, ["sample_attributes", "sample_title", "sample_description", "experiment_title", "sample_name",
                     "library_name"])
        return t.str.contains(TISSUE), m["study_acc"]
    if comp == "srav2":
        t = text(m, ["sample_attribute", "experiment_title", "description", "tissue"])
        return t.str.contains(TISSUE), m["study_accession"]
    if comp == "gtexv2":
        # Snaptron gtexv2 sample rows are offset against their header, so find the tissue by exact field match
        vals = m.drop(columns=["rail_id"]).fillna("").astype(str)
        smts = vals.apply(lambda r: next((v for v in r if v in ("Colon", "Small Intestine") or v.startswith("Colon - ")
                                          or v.startswith("Small Intestine - ")), ""), axis=1)
        return smts.ne(""), smts.str.split(" - ").str[0]
    if comp == "gtex":
        t = m["SMTS"].fillna("") + " " + m["SMTSD"].fillna("")
        return t.str.contains(TISSUE), m["SMTS"]
    if comp == "tcgav2":
        proj = "TCGA-" + m["sample"].fillna("")   # header offset: the 'sample' column holds the project name
        return proj.isin(["TCGA-COAD", "TCGA-READ"]), proj
    if comp == "tcga":
        proj = m["gdc_cases.project.project_id"].fillna("")
        return proj.isin(["TCGA-COAD", "TCGA-READ"]), proj
    if comp == "encode1159":
        t = m["Biosample term name"].fillna("")
        return t.str.contains(TISSUE), m["Experiment accession"]
    raise ValueError(comp)


rows = []
for comp in COMPS:
    p = pd.read_csv(RES / "per_sample" / f"{comp}.tsv", sep="\t")
    m = pd.read_csv(D / "snaptron_meta" / f"{comp}_meta.tsv.gz", sep="\t", dtype=str, quoting=3, low_memory=False)
    m["rail_id"] = m["rail_id"].astype(int)
    tis, study = flags(comp, m)
    m = m.assign(intestinal=tis.values.astype(bool), study=study.values)
    d = p.merge(m[["rail_id", "intestinal", "study"]], on="rail_id", how="left")
    d["intestinal"] = d["intestinal"].astype("boolean").fillna(False).astype(bool)
    d["f"] = np.where(d["incoming"] > 0, d["tail"] / d["incoming"].clip(lower=1), np.nan)
    d.sort_values("rail_id").to_csv(RES / f"runs_{comp}.tsv.gz", sep="\t", index=False,
                                      compression={"method": "gzip", "mtime": 0})   # no timestamp in the gzip header
    for subset, s in (("all", d), ("intestinal", d[d.intestinal])):
        for thr in (0, MIN_INCOMING):
            q = s[s.incoming >= thr]
            rows.append(dict(compilation=comp, subset=subset, min_incoming=thr, runs=len(q),
                             studies=q["study"].nunique(), incoming=int(q.incoming.sum()), tail=int(q["tail"].sum()),
                             runs_with_tail=int((q["tail"] > 0).sum()),
                             runs_f_ge_0p10=int(((q.incoming >= MIN_INCOMING) & (q.f >= 0.10)).sum()),
                             tail_acceptor_any=int(q.tail_acceptor_any.sum()),
                             pooled_f=q["tail"].sum() / q.incoming.sum() if q.incoming.sum() else np.nan,
                             median_f=float(q.f.median()) if len(q) else np.nan))
    if comp == "srav3h":
        x = d[d.intestinal & (d.incoming >= MIN_INCOMING)]
        st = (x.groupby("study").agg(runs=("rail_id", "size"), incoming=("incoming", "sum"), tail=("tail", "sum"))
              .reset_index().sort_values(["incoming", "study"], ascending=[False, True]))
        st.to_csv(RES / "srav3h_intestinal_studies.tsv", sep="\t", index=False)
        tr = d[d["tail"] > 0].merge(m[["rail_id", "run_acc", "study_acc", "sample_title"]], on="rail_id")
        tr.to_csv(RES / "srav3h_tail_runs.tsv", sep="\t", index=False)

res = pd.DataFrame(rows)
res.to_csv(RES / "census_summary.tsv", sep="\t", index=False)
with pd.option_context("display.width", 200):
    print(res.to_string(index=False))
