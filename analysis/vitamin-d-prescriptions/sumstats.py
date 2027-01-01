"""Readers for the public summary statistics used by this analysis (no network access).

All of Us "All by All": one JSON per variant (GRCh38 chrom-pos-ref-alt) with one row per phenotype; estimates are per
copy of the alternative allele, meta-analysed across genetic ancestry groups. /api/analyses gives descriptions and
case counts.
FinnGen + MVP + UK Biobank browser: one JSON per variant with one row per endpoint holding the per-study estimates
(fg = FinnGen, mvp_eur / mvp_afr / mvp_amr = Million Veteran Program, ukbb = UK Biobank) and the portal's meta-analyses.
These readers (fmu_variant, study, ivw) are not used by this analysis: no script calls them, and fetch_data.sh does
not download browser files.
Pan-UKB: rows of the per-phenotype flat files (GRCh37) saved by fetch_data.sh with their header line.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

AOU_COLS = ["phenotype", "beta", "se", "pvalue", "n", "n_pops", "af", "af_cases", "af_controls", "hq_pheno",
            "hq_exp_ac"]


def num(x):
    """Float from a portal field; None, 'NA' and '' become NaN."""
    if x is None or x == "NA" or x == "":
        return float("nan")
    return float(x)


def aou_meta(path):
    """Phenotype table of the All by All meta-analysis: analysis_id -> description, category, n_cases, n_controls."""
    rows = json.loads(Path(path).read_text())
    if not rows:
        raise ValueError(f"empty phenotype table {path}")
    df = pd.DataFrame(rows)
    df = df[df.ancestry_group == "META"][["analysis_id", "description", "category", "n_cases", "n_controls"]]
    if df.analysis_id.duplicated().any():
        raise ValueError("duplicate analysis_id in the META phenotype table")
    return df.set_index("analysis_id")


def aou_variant(path, vid):
    """All rows of one All by All variant file, checked to be the expected variant, meta-analysis, genomes."""
    q = json.loads(Path(path).read_text())["data"]
    if not q:
        raise ValueError(f"no rows in {path}")
    z = pd.DataFrame(q)
    if not (z.variant_id.eq("chr" + vid).all() and z.ancestry.eq("meta").all() and z.sequencing_type.eq("genome").all()):
        raise ValueError(f"{path}: unexpected variant, ancestry or sequencing type")
    if z.phenotype.duplicated().any():
        raise ValueError(f"{path}: duplicated phenotypes")
    return z[AOU_COLS].set_index("phenotype")


def fmu_variant(path, vid):
    """FinnGen + MVP + UKB browser rows of one variant (vid as chrom-pos-ref-alt), indexed by endpoint."""
    j = json.loads(Path(path).read_text())
    res = j["results"]
    if not res:
        raise ValueError(f"no rows in {path}")
    chrom, pos, ref, alt = vid.split("-")
    v = j["variant"]
    if str(v["chr"]) != chrom or int(v["pos"]) != int(pos) or v["ref"] != ref or v["alt"] != alt:
        raise ValueError(f"{path}: file is for another variant {v.get('varid')}")
    out = {}
    for r in res:
        # Endpoints without a reported estimate carry no variant fields (the browser lists only some results).
        if "chr" in r and (str(r["chr"]) != chrom or int(r["pos"]) != int(pos) or r["ref"] != ref or r["alt"] != alt):
            raise ValueError(f"{path}: row for another variant {r.get('SNP')}")
        if r["phenocode"] in out:
            raise ValueError(f"{path}: duplicated endpoint {r['phenocode']}")
        out[r["phenocode"]] = r
    return out


def study(row, prefix):
    """(beta, se, p) of one study or meta-analysis field group in a browser row."""
    if prefix == "all":
        return num(row["beta"]), num(row["sebeta"]), num(row["pval"])
    if prefix.startswith("leave_"):
        return (num(row[prefix + "_inv_var_meta_beta"]), num(row[prefix + "_inv_var_meta_sebeta"]),
                num(row[prefix + "_inv_var_meta_p"]))
    return num(row[prefix + "_beta"]), num(row[prefix + "_sebeta"]), num(row[prefix + "_pval"])


def ivw(pairs):
    """Fixed-effect inverse-variance meta-analysis of (beta, se) pairs: beta, se, two-sided P, Cochran Q, het P."""
    from scipy.stats import chi2, norm
    w = [1 / s ** 2 for _, s in pairs]
    b = sum(wi * bi for wi, (bi, _) in zip(w, pairs)) / sum(w)
    se = math.sqrt(1 / sum(w))
    q = sum(wi * (bi - b) ** 2 for wi, (bi, _) in zip(w, pairs))
    return b, se, 2 * norm.sf(abs(b / se)), q, chi2.sf(q, len(pairs) - 1)


def diff_conservative(b1, s1, b2, s2):
    """Difference b1 - b2 with the conservative standard error s1 + s2 (valid for any correlation of the two
    estimates, as when one case set contains the other). Returns diff, se, lower, upper (95%), two-sided P."""
    from scipy.stats import norm
    d, s = b1 - b2, s1 + s2
    return d, s, d - 1.96 * s, d + 1.96 * s, 2 * norm.sf(abs(d) / s)


def pan_rows(path):
    """Pan-UKB rows saved by fetch_data.sh (header line plus the rows of the queried region)."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    if df.empty:
        raise ValueError(f"no rows in {path}")
    return df


def pan_lookup(df, chrom, pos, ref, alt):
    """The single Pan-UKB row of one variant (GRCh37), as a dict of floats where possible."""
    hit = df[(df["chr"] == str(chrom)) & (df["pos"] == str(pos)) & (df["ref"] == ref) & (df["alt"] == alt)]
    if len(hit) != 1:
        raise ValueError(f"{len(hit)} Pan-UKB rows for {chrom}:{pos}:{ref}:{alt}")
    r = hit.iloc[0].to_dict()
    keep = ("beta_", "se_", "neglog10_pval_", "af_")
    return {k: (num(v) if k.startswith(keep) else v) for k, v in r.items()}
