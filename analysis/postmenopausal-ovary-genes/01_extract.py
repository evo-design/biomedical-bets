"""Extract the ovary columns of the GTEx v8 gene TPM table (all 56,200 genes) into one smaller file."""
import gzip

import pandas as pd

from common import GTEX, OVARY_TPM, TPM_GCT

sa = pd.read_csv(GTEX / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
ov = set(sa.loc[sa.SMTSD == "Ovary", "SAMPID"])
with gzip.open(TPM_GCT, "rt") as fh:
    fh.readline(); fh.readline()
    header = fh.readline().rstrip("\n").split("\t")
keep = sorted(c for c in header[2:] if c in ov)
if not keep:
    raise RuntimeError("no ovary samples found in the TPM table")
tpm = pd.read_csv(TPM_GCT, sep="\t", skiprows=2, usecols=["Name", "Description"] + keep)
tpm = tpm.set_index("Name")[["Description"] + keep]
print(f"ovary samples in the attributes: {len(ov)}; with TPM: {len(keep)}; genes: {len(tpm)}")
tpm.to_csv(OVARY_TPM, sep="\t", float_format="%.4g", compression={"method": "gzip", "mtime": 0})
