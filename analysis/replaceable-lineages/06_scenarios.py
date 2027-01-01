"""Step 06: the strict-rule census and its adjusted versions, on ACS 2026 and ACS 2025 deaths.

Scenarios (all at vital ceiling T = 20 and tumour threshold log2 EB++ >= 8, best single gene):
  S0  strict rule: STRICT vital set, stomach vital, bulk check on (calibration failed);
  S1  adjusted: S0 with pancreas credited by its best qualifying gene other than CUZD1, whose signal tracks normal
      acinar tissue in pancreatic tumours (05_diagnostics.py);
  S2  adjusted: S1 with prostate coverage x 0.83 (treatment-emergent small-cell neuroendocrine prostate cancer in 17% of
      metastatic castration-resistant biopsies);
  S3  adjusted, calibrated variant: STRICT, stomach replaceable, single-cell vital filter only (passes 4 of 5 positive
      controls), with the S1 and S2 corrections and melanoma coverage from SKCM metastases;
  S4  S3 with pancreas credited with CLDN18.2 at the immunohistochemistry eligibility of two pancreatic cancer cohorts
      (0.267, 0.404) or at the TCGA gene-level CLDN18 proxy (upper bound).
Each is computed with B-cell shares of non-Hodgkin lymphoma deaths of 0.80, 0.85 and 0.90.
Writes results/final_scenarios.tsv and results/scenario_sites.tsv (per-site deaths and coverage, ACS 2026, share 0.85).
"""
import pandas as pd

from common import (RES, TCGA_EXPR, TCGA_SAMPLES, SITES, GROUP, B_SHARES, B_SHARE, NEPC_FACTOR, CLDN18_IHC,
                    TUMOUR_THR, COHORT, load_deaths, site_deaths)

T_USED = 20


def main():
    cov = pd.read_csv(RES / "coverage_by_site.tsv", sep="\t")
    ph = pd.read_csv(RES / "tumor_intrinsic.tsv", sep="\t", dtype={"code": str})
    gm = pd.read_csv(RES / "tcga_gene_map.tsv", sep="\t").set_index("sym")["tcga"]
    cal = pd.read_csv(RES / "calibration.tsv", sep="\t")
    X = pd.read_parquet(TCGA_EXPR)
    si = pd.read_parquet(TCGA_SAMPLES).set_index("sample")

    def phf(cohort, code, gene):
        r = ph[(ph.cohort == cohort) & (ph.code == code) & (ph.gene == gene)]
        assert len(r) == 1, (cohort, code, gene)
        return float(r.frac_pos.iloc[0])

    def calibrated(vset, stom, bulk):
        c = cal[(cal.vset == vset) & (cal.stomach_replaceable == stom) & (cal.use_bulk == bulk) & (cal["T"] == T_USED)]
        assert len(c) == 1
        return c.iloc[0]

    def base(vset, stom, bulk):
        c = calibrated(vset, stom, bulk)
        assert int(c["calibrated_T"]) == T_USED, "the most lenient T at which all negatives fail must be 20"
        r = cov[(cov.vset == vset) & (cov.stomach_replaceable == stom) & (cov["T"] == T_USED) &
                (cov.use_bulk == bulk) & (cov.thr == TUMOUR_THR)]
        return {x.site: dict(frac=float(x.frac_best), gene=str(x.best_gene) if isinstance(x.best_gene, str) else "",
                             genes=str(x.qual_genes) if isinstance(x.qual_genes, str) else "") for x in r.itertuples()}

    def pancreas_without_cuzd1(fr):
        """Best qualifying pancreas gene other than CUZD1 (positive fraction in TCGA PAAD primaries)."""
        assert fr["Pancreas"]["gene"] == "CUZD1", fr["Pancreas"]
        others = [g for g in fr["Pancreas"]["genes"].split(",") if g and g != "CUZD1"]
        types, codes = COHORT["pancreas"]
        s = si[si["cancer_type"].isin(types) & si["sample_type_code"].isin(codes)].index
        M = X.loc[[x for x in s if x in X.index]]
        best = max(((float((M[gm[g]].dropna() >= TUMOUR_THR).mean()), g) for g in others), default=(0.0, ""))  # measured tumours
        print("pancreas qualifying genes other than CUZD1:", others, "-> best", best)
        out = {k: dict(v) for k, v in fr.items()}
        out["Pancreas"]["frac"], out["Pancreas"]["gene"] = best
        return out

    D = {2026: load_deaths(2026), 2025: load_deaths(2025)}
    rows, site_rows = [], []

    def record(name, fr, note, stom, calib):
        sites = [s for s in SITES if s[2] != "stomach" or stom]
        for year in (2026, 2025):
            for b in B_SHARES:
                tot = sum(site_deaths(D[year], row, b) * fr[lab]["frac"] for lab, row, lin, coh in sites)
                organ = sum(site_deaths(D[year], row, b) for lab, row, lin, coh in sites)
                rows.append(dict(scenario=name, deaths_source=f"ACS{year}", bcell_share_NHL=b, deaths=tot,
                                 share_pct=100 * tot / D[year]["All sites"], organ_deaths=organ,
                                 organ_ceiling_pct=100 * organ / D[year]["All sites"],
                                 n_pos_controls=int(calib["n_pos_qualify"]), pancreas_frac=fr["Pancreas"]["frac"],
                                 prostate_frac=fr["Prostate"]["frac"], breast_frac=fr["Breast"]["frac"], note=note))
        for lab, row, lin, coh in sites:
            d = site_deaths(D[2026], row, B_SHARE)
            site_rows.append(dict(scenario=name, site=lab, group=GROUP[lab], deaths=d, frac=fr[lab]["frac"],
                                  covered=d * fr[lab]["frac"], gene=fr[lab]["gene"]))

    c0 = calibrated("STRICT", False, True)
    f0 = base("STRICT", False, True)
    record("S0_primary", f0, "STRICT, stomach vital, bulk check on", False, c0)
    f1 = pancreas_without_cuzd1(f0)
    record("S1_minus_CUZD1", f1, "S0 without the CUZD1 acinar artefact", False, c0)
    f2 = {k: dict(v) for k, v in f1.items()}
    f2["Prostate"]["frac"] *= NEPC_FACTOR
    record("S2_prostate_x0.83", f2, "S1 with prostate x 0.83", False, c0)
    c3 = calibrated("STRICT", True, False)
    f3 = pancreas_without_cuzd1(base("STRICT", True, False))
    f3["Prostate"]["frac"] *= NEPC_FACTOR
    assert f3["Melanoma of the skin"]["gene"] == "TYR", f3["Melanoma of the skin"]
    f3["Melanoma of the skin"]["frac"] = phf("SKCM", "06", "TYR")
    record("S3_calibrated_variant", f3, "STRICT, stomach replaceable, single-cell filter; S1, S2 and SKCM metastases",
           True, c3)
    for lab, v in [("low_IHC", CLDN18_IHC["low_IHC"]), ("high_IHC", CLDN18_IHC["high_IHC"]),
                   ("TCGA_bulk_proxy", phf("PAAD", "01", "CLDN18"))]:
        f4 = {k: dict(x) for k, x in f3.items()}
        f4["Pancreas"]["frac"] = max(f4["Pancreas"]["frac"], v)
        f4["Pancreas"]["gene"] = "CLDN18.2"
        note = f"S3 + pancreas CLDN18.2 at {v:.4f}"
        if lab == "TCGA_bulk_proxy":
            # the gene-level upper bound bypasses the lung CLDN18.1 filter, so it is applied to stomach as well; the
            # staining-rate versions use pancreatic cohorts and leave stomach at its qualifying gene
            vs = phf("STAD", "01", "CLDN18")
            if vs > f4["Stomach"]["frac"]:
                f4["Stomach"]["frac"], f4["Stomach"]["gene"] = vs, "CLDN18.2"
            note += f", stomach at {f4['Stomach']['frac']:.4f}"
        record("S4_CLDN18.2_" + lab, f4, note, True, c3)
    res = pd.DataFrame(rows)
    res.to_csv(RES / "final_scenarios.tsv", sep="\t", index=False, float_format="%.6f")
    pd.DataFrame(site_rows).to_csv(RES / "scenario_sites.tsv", sep="\t", index=False, float_format="%.6f")
    print(res[res.bcell_share_NHL == B_SHARE].drop(columns=["note"]).to_string())
    print("range over all rows: %.2f - %.2f" % (res.share_pct.min(), res.share_pct.max()))
    post = res[res.scenario != "S0_primary"]
    print("range over adjusted rows: %.2f - %.2f" % (post.share_pct.min(), post.share_pct.max()))


if __name__ == "__main__":
    main()
