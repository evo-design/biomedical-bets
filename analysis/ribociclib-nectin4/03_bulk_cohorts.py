"""NECTIN4 in three bulk data sets that bear on the FELINE result.

  POETIC (GSE105777): paired biopsies at baseline and surgery after about two weeks of an aromatase inhibitor, or
      untreated controls (Illumina HT-12 array, probe ILMN_1749044). Does an aromatase inhibitor alone lower NECTIN4?
  NeoPalAna (GSE93204): paired biopsies after four weeks of anastrozole (C1D1) and after palbociclib was added for
      15 days (C1D15) (Agilent two-colour array against a reference, probe A_23_P46441). Within-patient change.
  MCF-7 xenografts (GSE124854): RNA-seq of flank tumors from mice given vehicle, ribociclib, palbociclib or
      abemaciclib. log2(1 + CPM) per tumor, averaged within mouse, Welch comparison with vehicle.

Writes results/bulk_cohorts.tsv, results/xenograft_mice.tsv, results/poetic_pairs.tsv, results/neopalana_pairs.tsv and
results/numbers_bulk.json.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

GEO = DATA / "ribociclib-nectin4" / "dl" / "geo"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
NUM = {}


def probe_for(annot, symbol="NECTIN4"):
    """Probes annotated to exactly this gene symbol in a GEO platform .annot file."""
    with gzip.open(annot, "rt") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                break
        t = pd.read_csv(fh, sep="\t", usecols=[0, 2], dtype=str, comment="!", quoting=3)
    t.columns = ["ID", "symbol"]
    return sorted(t.loc[t["symbol"] == symbol, "ID"])


def series_matrix(path, probes):
    """Sample table (title, geo accession, characteristics) and the expression rows for `probes`."""
    meta, vals = {}, {}
    chars = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            head = line.split("\t", 1)[0].strip('"')
            if not (head.startswith("!Sample") or head == "ID_REF" or head in probes):
                continue
            f = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if f[0] == "!Sample_title":
                meta["title"] = f[1:]
            elif f[0] == "!Sample_geo_accession":
                meta["gsm"] = f[1:]
            elif f[0].startswith("!Sample_characteristics"):
                chars.append(f[1:])
            elif f[0] == "ID_REF":
                cols = f[1:]
            elif f[0] in probes:
                vals[f[0]] = np.array([float(x) if x not in ("", "null", "NA") else np.nan for x in f[1:]])
    m = pd.DataFrame(meta)
    for c in chars:
        for j, v in enumerate(c):
            if ": " in v:
                k, x = v.split(": ", 1)
                m.loc[j, k] = x
    if list(m["gsm"]) != cols:
        raise ValueError(f"{path.name}: sample order differs between header and table")
    for p in probes:
        if p not in vals:
            raise ValueError(f"{path.name}: probe {p} not found")
        m[p] = vals[p]
    return m


def welch(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    d = a.mean() - b.mean()
    q = stats.t.ppf(0.975, df)
    return float(d), float(d - q * se), float(d + q * se), float(2 * stats.t.sf(abs(d / se), df))


def one_sample(x):
    x = np.asarray(x, float)
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(len(x))
    q = stats.t.ppf(0.975, len(x) - 1)
    return float(m), float(m - q * se), float(m + q * se), float(stats.ttest_1samp(x, 0).pvalue)


rows = []


def record(key, cohort, contrast, n1, n0, est):
    NUM[key] = {"est": est[0], "lo": est[1], "hi": est[2], "p": est[3], "n1": int(n1), "n0": int(n0)}
    rows.append({"key": key, "cohort": cohort, "contrast": contrast, "n1": n1, "n0": n0,
                 "est": est[0], "lo": est[1], "hi": est[2], "p": est[3]})


# ------------------------------------------------------------------ POETIC
pp = probe_for(GEO / "GPL10558.annot.gz")
if pp != ["ILMN_1749044"]:
    raise ValueError(f"unexpected NECTIN4 probes on GPL10558: {pp}")
m = series_matrix(GEO / "GSE105777_series_matrix.txt.gz", pp)
tr = m["title"].str.extract(r"^AI\.Treated\.(?P<num>\d+)(?P<tp>[BS])$")
ct = m["title"].str.extract(r"^(?P<num>\d+)(?P<tp>[DS]) \[reanalysis\]$")
m["group"] = np.where(tr["num"].notna(), "AI", np.where(ct["num"].notna(), "control", None))
m["num"] = tr["num"].fillna(ct["num"])
m["tp"] = tr["tp"].fillna(ct["tp"]).replace({"D": "B"})
if m["group"].isna().any():
    raise ValueError(f"POETIC: unparsed titles {m.loc[m.group.isna(), 'title'].tolist()[:5]}")
w = m.pivot_table(index=["group", "num"], columns="tp", values=pp[0], aggfunc="first").dropna().reset_index()
w["delta"] = w["S"] - w["B"]
w.sort_values(["group", "num"]).to_csv(RES / "poetic_pairs.tsv", sep="\t", index=False, float_format="%.6g")
a, c = w.loc[w.group == "AI", "delta"], w.loc[w.group == "control", "delta"]
record("poetic_ai_within", "POETIC", "aromatase inhibitor, surgery minus baseline", len(a), 0, one_sample(a))
record("poetic_control_within", "POETIC", "untreated, surgery minus baseline", len(c), 0, one_sample(c))
record("poetic_ai_minus_control", "POETIC", "aromatase inhibitor minus untreated change", len(a), len(c), welch(a, c))

# ------------------------------------------------------------------ NeoPalAna
pn = probe_for(GEO / "GPL6480.annot.gz")
if pn != ["A_23_P46441"]:
    raise ValueError(f"unexpected NECTIN4 probes on GPL6480: {pn}")
m = series_matrix(GEO / "GSE93204_series_matrix.txt.gz", pn)
m["pid"] = m["patient id"]
m["tp"] = m["treatment"]
if not set(m["tp"]) <= {"Baseline", "C1D1", "C1D15", "Surgery"}:
    raise ValueError(f"NeoPalAna: unexpected time points {set(m['tp'])}")
if m.duplicated(["pid", "tp"]).any():
    raise ValueError("NeoPalAna: duplicated patient and time point")
w = m.pivot_table(index="pid", columns="tp", values=pn[0], aggfunc="first")
wp = w[["C1D1", "C1D15"]].dropna().copy()
wp["delta"] = wp["C1D15"] - wp["C1D1"]
wp.reset_index().sort_values("pid").to_csv(RES / "neopalana_pairs.tsv", sep="\t", index=False, float_format="%.6g")
record("neopalana_palbo_added", "NeoPalAna", "C1D15 minus C1D1 (palbociclib added to anastrozole)", len(wp), 0,
       one_sample(wp["delta"]))
NUM["neopalana_n_up"] = int((wp["delta"] > 0).sum())
wa = w[["Baseline", "C1D1"]].dropna()
record("neopalana_anastrozole", "NeoPalAna", "C1D1 minus baseline (four weeks of anastrozole)", len(wa), 0,
       one_sample(wa["C1D1"] - wa["Baseline"]))

# ------------------------------------------------------------------ MCF-7 xenografts
cnt = pd.read_csv(GEO / "GSE124854_combined_counts.csv.gz", index_col=0)
xm = series_matrix(GEO / "GSE124854_series_matrix.txt.gz", [])
xm["col"] = xm["title"].str.extract(r"^(\d+[LR])_")[0]
xm["mouse"] = xm["col"].str[:-1]
xm["drug"] = xm["drug treatment"]
if set(xm["col"]) != set(cnt.columns):
    raise ValueError("xenograft: count columns and GEO samples differ")
ENSG = "ENSG00000143217"   # NECTIN4
cpm = np.log2(1 + 1e6 * cnt.loc[ENSG, xm["col"]].values / cnt[xm["col"]].sum(axis=0).values)
xm["y"] = cpm
if (xm.groupby("mouse")["drug"].nunique() > 1).any():
    raise ValueError("xenograft: a mouse has two drug labels")
mice = xm.groupby("mouse").agg(drug=("drug", "first"), y=("y", "mean"), n_tumors=("y", "size"),
                               dose=("concentration (mg/kg)", "first")).reset_index()
mice["mouse_num"] = mice["mouse"].astype(int)
mice.sort_values("mouse_num").drop(columns="mouse_num").to_csv(RES / "xenograft_mice.tsv", sep="\t", index=False,
                                                                 float_format="%.6g")
veh = mice.loc[mice.drug == "Vehicle", "y"]
NUM["xeno_n_tumors"] = int(len(xm))
NUM["xeno_n_mice"] = int(len(mice))
for lab, drugs in (("ribo_palbo", {"Ribociclib", "Palbociclib"}), ("ribociclib", {"Ribociclib"}),
                   ("palbociclib", {"Palbociclib"}), ("abemaciclib", {"Abemaciclib"})):
    t = mice.loc[mice.drug.isin(drugs), "y"]
    record(f"xeno_{lab}", "MCF-7 xenograft", f"{'/'.join(sorted(drugs))} minus vehicle", len(t), len(veh),
           welch(t, veh))
# ribociclib and palbociclib were given at 150 mg/kg only, abemaciclib at five doses (25 to 150 mg/kg): abemaciclib at
# the matched dose and at the three highest doses
if set(mice.loc[mice.drug.isin({"Ribociclib", "Palbociclib"}), "dose"].astype(float)) != {150.0}:
    raise ValueError("xenograft: ribociclib or palbociclib dose is not 150 mg/kg throughout")
abe = mice[mice.drug == "Abemaciclib"].assign(dose=lambda d: d["dose"].astype(float))
NUM["xeno_abemaciclib_doses"] = sorted(int(x) for x in abe["dose"].unique())
for lab, keep in (("abemaciclib_150", abe["dose"] == 150), ("abemaciclib_100_150", abe["dose"] >= 100)):
    t = abe.loc[keep, "y"]
    record(f"xeno_{lab}", "MCF-7 xenograft", f"Abemaciclib {lab.split('_', 1)[1]} mg/kg minus vehicle", len(t),
           len(veh), welch(t, veh))

pd.DataFrame(rows).to_csv(RES / "bulk_cohorts.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(NUM, open(RES / "numbers_bulk.json", "w"), indent=1, sort_keys=True)
print(pd.DataFrame(rows).to_string())
