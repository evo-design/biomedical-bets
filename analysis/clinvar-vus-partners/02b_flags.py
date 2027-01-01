"""Why the conflict flag persists after the original pair agrees.

    python3 analysis/clinvar-vus-partners/02b_flags.py

For every trajectory in which the partner followed and the first mover kept its call to the end release, list the
other eligible clinical submissions on the variant at the end release (excluding the original two) and classify the
variant: flagged conflicting with another submission in the opposite family, flagged conflicting with only uncertain
other submissions, or no longer flagged. Reads results/events.tsv and PQ/<end>_ss.parquet (scanned lazily, so this
step is light). Writes results/flag_reasons.tsv and results/flag_reasons.json.
"""
import json

import polars as pl

from common import B_TERMS, NO_CRITERIA, P_TERMS, PQ, RES

ev = pl.read_csv(RES / "events.tsv", separator="\t", infer_schema_length=0)
ev = ev.filter((pl.col("outcome") == "followed") & (pl.col("lead_famE") == pl.col("dir")))
FAM = {**{t: "P" for t in P_TERMS}, **{t: "B" for t in B_TERMS}, "uncertain significance": "V"}
rows = []
for cohort, sub in ev.group_by("cohort", maintain_order=True):
    end = cohort.split(">")[-1]
    vids = sub["VariationID"].to_list()
    ss = (pl.scan_parquet(PQ / f"{end}_ss.parquet")
          .filter(pl.col("VariationID").is_in(vids))
          .with_columns(pl.col("SCV").str.split(".").list.get(0).alias("root"),
                        pl.col("ClinicalSignificance").str.strip_chars().str.to_lowercase()
                        .replace(FAM, default="O").alias("fam"),
                        (pl.col("CollectionMethod").str.to_lowercase().str.contains("clinical testing", literal=True)
                         & ~pl.col("ReviewStatus").str.to_lowercase().is_in(list(NO_CRITERIA))).alias("elig"))
          .unique(subset=["VariationID", "root"], keep="first", maintain_order=True)
          .filter(pl.col("elig"))
          .collect())
    for r in sub.iter_rows(named=True):
        others = ss.filter((pl.col("VariationID") == r["VariationID"])
                           & ~pl.col("root").is_in([r["lead_root"], r["foll_root"]]))
        fams = set(others["fam"].to_list())
        opp = "B" if r["dir"] == "P" else "P"
        if r["conflict_end"] != "True":
            reason = "not_flagged"
        elif opp in fams:
            reason = "other_opposite"
        elif "V" in fams:
            reason = "other_uncertain_only"
        else:
            reason = "flagged_other"
        rows.append(dict(cohort=cohort, VariationID=r["VariationID"], dir=r["dir"], n_other=others.height,
                         other_P=int((others["fam"] == "P").sum()), other_B=int((others["fam"] == "B").sum()),
                         other_V=int((others["fam"] == "V").sum()), reason=reason))
out = pl.DataFrame(rows).sort(["cohort", "VariationID"])
out.write_csv(RES / "flag_reasons.tsv", separator="\t")
summ = {"agreeing_pairs": out.height,
        "reasons": {k: int(v) for k, v in sorted(zip(*out["reason"].value_counts().to_dict(as_series=False).values()))}}
(RES / "flag_reasons.json").write_text(json.dumps(summ, indent=1, sort_keys=True) + "\n")
print(summ)
