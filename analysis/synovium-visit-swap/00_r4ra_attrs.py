"""Fetch ENA sample attributes (visit, CDAI response) for the R4RA runs from patients biopsied at weeks 0 and 16.

Called by fetch_data.sh when r4ra/r4ra_sample_attrs.tsv is missing. One request per sample, one second apart.
"""
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

from common import DATA

R = DATA / "r4ra"


def paired_runs():
    runs = pd.read_table(R / "PRJEB52174_runs.tsv")
    stem = runs.submitted_ftp.str.split(";").str[0].str.rsplit("/", n=1).str[1]
    pw = stem.str.extract(r"^(R4RAPAT\d+)-(week0|week16)-R1\.fastq\.gz$")
    runs["patient"], runs["week"] = pw[0], pw[1]
    if runs.patient.isna().any():
        raise RuntimeError(f"unparsed submitted file names: {list(stem[runs.patient.isna()][:5])}")
    n = runs.groupby("patient").week.nunique()
    keep = runs[runs.patient.isin(n[n == 2].index)]
    if keep.groupby(["patient", "week"]).size().max() != 1:
        raise RuntimeError("a patient has more than one run at one visit")
    return keep.sort_values(["patient", "week"]).reset_index(drop=True)


if __name__ == "__main__":
    keep = paired_runs()
    rows = []
    for _, r in keep.iterrows():
        url = f"https://www.ebi.ac.uk/ena/browser/api/xml/{r.sample_accession}"
        for t in range(5):
            try:
                x = urllib.request.urlopen(url, timeout=120).read()
                break
            except (TimeoutError, urllib.error.URLError) as e:
                print(f"retry {t + 1} for {r.sample_accession}: {e}")
                if t == 4:
                    raise
                time.sleep(15 * (t + 1))
        att = {a.findtext("TAG"): a.findtext("VALUE") for a in ET.fromstring(x).iter("SAMPLE_ATTRIBUTE")}
        rows.append(dict(run_accession=r.run_accession, sample_accession=r.sample_accession,
                         visit=att.get("visit"), response=att.get("cdai.response.status.v7"),
                         individual=att.get("individual")))
        time.sleep(1.0)
    df = pd.DataFrame(rows)
    df.to_csv(R / "r4ra_sample_attrs.tsv", sep="\t", index=False)
    print(df.shape, df.response.value_counts().to_dict())
