"""Choose the sequencing runs to re-quantify from raw reads.

GSE198520: 10 donors (20 runs) drawn with numpy seed 246 from the donors with both visits in the ENA run report,
using only run titles (no expression values). R4RA: every run of the 45 patients biopsied at weeks 0 and 16.
Writes results/runs_gse198520.tsv, results/runs_r4ra.tsv and results/runs_all.tsv (run, layout, spots to stream).
"""
import numpy as np
import pandas as pd

from common import DATA, RES
import importlib

r4ra = importlib.import_module("00_r4ra_attrs")

ena = pd.read_table(DATA / "ena" / "PRJNA815686_runs.tsv")
ena["donor"] = ena.sample_title.str.rsplit("_", n=1).str[0]
ena["visit"] = ena.sample_title.str.rsplit("_", n=1).str[1]
assert set(ena.visit) == {"pre", "post"} and len(ena) == 92
cnt = ena.groupby("donor").visit.nunique()
frame = sorted(cnt[cnt == 2].index)
rng = np.random.default_rng(246)
donors = [frame[i] for i in sorted(rng.choice(len(frame), size=10, replace=False))]
sel = ena[ena.donor.isin(donors)].sort_values(["donor", "visit"])
sel = sel[["run_accession", "sample_alias", "sample_title", "donor", "visit", "library_layout", "read_count"]]
sel.to_csv(RES / "runs_gse198520.tsv", sep="\t", index=False)

rr = r4ra.paired_runs()[["run_accession", "patient", "week", "library_layout", "read_count"]]
rr.to_csv(RES / "runs_r4ra.tsv", sep="\t", index=False)

allr = pd.concat([sel.assign(spots=5_000_000)[["run_accession", "library_layout", "spots"]],
                  rr.assign(spots=3_000_000)[["run_accession", "library_layout", "spots"]]])
allr.to_csv(RES / "runs_all.tsv", sep="\t", index=False, header=False)
print(f"GSE198520: {len(sel)} runs from {sel.donor.nunique()} donors "
      f"({sel.donor.str.split('_').str[0].value_counts().to_dict()}); R4RA: {len(rr)} runs, {rr.patient.nunique()} patients")
