#!/usr/bin/env python3
"""Turn the cached Snaptron responses into per-sample tables.

Writes to DATA/<slug>/intermediate/:
  meta_<comp>.parquet         sample metadata subset (TCGA project, sample type, patient, barcode; GTEx tissue;
                              SRA study, titles and attributes)
  long_<locus>_<comp>.parquet one row per (sample, junction) with the read count, for every junction in the locus
Optional arguments restrict the run to the named compilations (default: all three).
"""
import sys

import pandas as pd
from sjg import COMPS, INTER, LOCI, SNAP, junction_file, read_junctions

INTER.mkdir(parents=True, exist_ok=True)
COLS = {
    "tcgav2": {"rail_id": "rail_id", "tcga_barcode": "barcode", "gdc_cases.project.project_id": "project",
               "gdc_cases.samples.sample_type": "sample_type", "gdc_cases.submitter_id": "patient"},
    "gtexv2": {"rail_id": "rail_id", "SUBJID": "donor", "SMTS": "tissue", "SMTSD": "tissue_detail",
               "SMTSISCH": "ischaemic_min"},
    "srav3h": {"rail_id": "rail_id", "study": "study", "study_title": "study_title",
               "study_abstract": "study_abstract", "sample_title": "sample_title",
               "sample_attributes": "sample_attributes", "experiment_title": "experiment_title",
               "library_source": "library_source", "library_selection": "library_selection"},
}
for comp in (sys.argv[1:] or COMPS):
    m = pd.read_csv(SNAP / f"{comp}_samples.tsv", sep="\t", usecols=list(COLS[comp]), dtype=str,
                    quoting=3, on_bad_lines="error", low_memory=False).rename(columns=COLS[comp])
    m["rail_id"] = m["rail_id"].astype(int)
    m = m.sort_values("rail_id").reset_index(drop=True)
    m.to_parquet(INTER / f"meta_{comp}.parquet", index=False)
    print(comp, len(m), "samples", flush=True)
    for locus in LOCI:
        df = read_junctions(junction_file(comp, locus))
        rows = [(r, s, e, int(a), c) for s, e, a, sm in zip(df.start, df.end, df.annotated, df.samples)
                for r, c in sm.items()]
        lg = pd.DataFrame(rows, columns=["rail_id", "start", "end", "annotated", "count"])
        unknown = set(lg.rail_id) - set(m.rail_id)
        if unknown:
            raise SystemExit(f"{comp} {locus}: {len(unknown)} rail_ids missing from the sample table")
        lg = lg.sort_values(["start", "end", "rail_id"]).reset_index(drop=True)
        lg.to_parquet(INTER / f"long_{locus}_{comp}.parquet", index=False)
        print(" ", locus, len(df), "junctions", len(lg), "rows", flush=True)
print("done", flush=True)
