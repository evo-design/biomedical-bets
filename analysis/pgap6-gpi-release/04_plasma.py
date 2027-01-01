"""Effects of the two PGAP6 haplotypes on plasma proteins in UK Biobank Olink (Loya et al. 2025, n 47,745).

Inputs: results/olink_panel.tsv and results/scan_set.tsv (01_sets.py), the rows read by fetch_data.sh scan
(dl/loya_scan/<accession>.tsv), and results/ot_pqtl_sets.tsv (02_opentargets.py).

Alleles: rs2071916-C (the haplotype that carries PGAP6 valine 310, the I310V splice-QTL allele), rs3743887-A (PGAP6
tryptophan 567, R567W), rs28365941-C (the PDIA2 pancreatic signal), and rs3830160-G. z = beta / SE, aligned to these
alleles.

Outputs
  results/plasma_scan.tsv        every protein of the read set with z, beta, and P at the four variants
  results/lee_classes.tsv        proteins graded by Lee et al. 2020 Table 1 with their z at rs2071916-C
  results/tests.tsv              the tests below, one row each
Tests
  lee: |z| at rs2071916-C, PGAP6-sensitive proteins in cells (High, Medium, or Low in Table 1) against resistant ones
       (one-sided Mann-Whitney)
  heldout: |z| of GPI-anchored proteins outside the ten proteins named near PGAP6 against 200 random proteins that
       are neither GPI-anchored nor graded in Table 1 (one-sided Mann-Whitney)
  sign: direction of the GPI-anchored proteins (plus NCAM2 and prostasin) with |z| >= 4 at rs2071916-C
  pdia2: the PDIA2 pancreatic set at rs2071916-C against rs28365941-C
  ukbppp_gpi: GPI-anchored share of the UKB-PPP proteins whose Open Targets credible set carries either PGAP6 signal,
       against the Olink panel (one-sided Fisher)"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pgap6-gpi-release"
DL = DATA / "pgap6-gpi-release/dl"
RES = A / "results"
VARIANTS = {"rs2071916": ("16", 376476, "C"), "rs3743887": ("16", 374277, "A"), "rs28365941": ("16", 283138, "C"),
            "rs3830160": ("16", 369092, "G")}
NAMED_TARGETS = ["CNTN1", "CNTN3", "NCAM2", "LYPD3", "CFC1", "EFNA1", "EFNA4", "ART3", "UMOD", "PRSS8"]
PDIA2_SET = ["PDIA2", "AMY2A", "AMY2B", "CELA2A", "CELA3A", "CPB1", "CTRC", "PLA2G1B", "SERPINI2", "KIRREL2"]


def read_scan(acc):
    f = DL / f"loya_scan/{acc}.tsv"
    if not f.exists() or f.stat().st_size == 0:
        raise SystemExit(f"missing scan rows for {acc}: run fetch_data.sh scan")
    d = pd.read_csv(f, sep="\t", dtype=str)
    d.columns = [c.strip() for c in d.columns]
    out = {}
    for name, (chrom, pos, allele) in VARIANTS.items():
        r = d[(d.chromosome.str.strip() == chrom) & (d.base_pair_location.astype(int) == pos)]
        r = r[(r.effect_allele == allele) | (r.other_allele == allele)]
        if len(r) != 1:
            raise SystemExit(f"{acc}: expected one row at {name}, found {len(r)}")
        r = r.iloc[0]
        sign = 1.0 if r.effect_allele == allele else -1.0
        beta, se = sign * float(r.beta), float(r.standard_error)
        eaf = float(r.effect_allele_frequency)
        out[f"beta_{name}"] = beta
        out[f"se_{name}"] = se
        out[f"z_{name}"] = beta / se
        out[f"p_{name}"] = float(r.p_value)
        out[f"af_{name}"] = eaf if sign > 0 else 1 - eaf
        out["n"] = int(float(r.n))
    return out


def mw(a, b):
    return mannwhitneyu(np.abs(a), np.abs(b), alternative="greater").pvalue


def main():
    panel = pd.read_csv(RES / "olink_panel.tsv", sep="\t", dtype={"lee_class": str, "role": str}).fillna(
        {"lee_class": "", "role": ""})
    bonf = 0.05 / len(panel)                  # Bonferroni threshold over the whole Olink panel (2,923 proteins)
    scan = pd.read_csv(RES / "scan_set.tsv", sep="\t")
    sel = panel[panel.accession.isin(scan.accession)].copy()
    rows = [dict(accession=a, **read_scan(a)) for a in sel.accession]
    df = sel.merge(pd.DataFrame(rows), on="accession").sort_values("accession").reset_index(drop=True)
    df.to_csv(RES / "plasma_scan.tsv", sep="\t", index=False)
    z = df.set_index("protein").z_rs2071916
    tests = []

    # Lee 2020 classes
    lee = df[df.lee_class != ""].copy()
    lee["sensitive"] = lee.lee_class.isin(["High", "Medium", "Low"])
    lee[["protein", "lee_class", "sensitive", "z_rs2071916", "p_rs2071916", "z_rs3743887"]].sort_values(
        ["lee_class", "protein"]).to_csv(RES / "lee_classes.tsv", sep="\t", index=False)
    s, r = lee[lee.sensitive].z_rs2071916, lee[~lee.sensitive].z_rs2071916
    tests.append(dict(test="lee", n1=len(s), n2=len(r), median1=np.median(np.abs(s)), median2=np.median(np.abs(r)),
                      p=mw(s, r), note="sensitive vs resistant |z|"))
    for c in ["High", "Medium", "Low", "Resistant"]:
        g = lee[lee.lee_class == c]
        tests.append(dict(test=f"lee_{c}", n1=len(g), n2=int((g.p_rs2071916 < 5e-8).sum()),
                          median1=np.median(np.abs(g.z_rs2071916)), median2=np.nan, p=np.nan,
                          note="n graded; n at P < 5e-8"))

    # held-out GPI-anchored proteins against the random background
    held = df[df.gpi_any & ~df.protein.isin(NAMED_TARGETS)]
    bg = df[df.background.astype(bool)]
    tests.append(dict(test="heldout", n1=len(held), n2=len(bg), median1=np.median(np.abs(held.z_rs2071916)),
                      median2=np.median(np.abs(bg.z_rs2071916)), p=mw(held.z_rs2071916, bg.z_rs2071916),
                      note="held-out GPI |z| vs background |z|"))
    tests.append(dict(test="heldout_bonf", n1=int((held.p_rs2071916 < bonf).sum()),
                      n2=int((bg.p_rs2071916 < bonf).sum()), median1=np.nan, median2=np.nan, p=np.nan,
                      note=f"n at P < 0.05/{len(panel)}, held-out GPI and background"))
    tests.append(dict(test="heldout_gws", n1=int((held.p_rs2071916 < 5e-8).sum()),
                      n2=int((bg.p_rs2071916 < 5e-8).sum()), median1=np.nan, median2=np.nan, p=np.nan,
                      note="n at P < 5e-8, held-out GPI and background"))
    held[["protein", "z_rs2071916", "p_rs2071916", "z_rs3743887", "lee_class"]].sort_values("z_rs2071916").to_csv(
        RES / "heldout_gpi.tsv", sep="\t", index=False)

    # direction among strongly associated GPI-anchored proteins (with NCAM2 and prostasin)
    strong = df[(df.gpi_any | df.protein.isin(["NCAM2", "PRSS8"])) & (df.z_rs2071916.abs() >= 4)]
    tests.append(dict(test="sign", n1=len(strong), n2=int((strong.z_rs2071916 < 0).sum()), median1=np.nan,
                      median2=np.nan, p=np.nan, note="n with |z| >= 4; n lowered by rs2071916-C"))

    # the PDIA2 pancreatic set at the two signals
    pd2 = df[df.protein.isin(PDIA2_SET)]
    tests.append(dict(test="pdia2", n1=len(pd2), n2=np.nan, median1=np.median(np.abs(pd2.z_rs2071916)),
                      median2=np.median(np.abs(pd2.z_rs28365941)), p=np.nan,
                      note="PDIA2 set median |z| at rs2071916-C and at rs28365941-C"))
    tgt = df[df.protein.isin(NAMED_TARGETS)]
    tests.append(dict(test="targets_at_pdia2", n1=len(tgt), n2=np.nan, median1=np.median(np.abs(tgt.z_rs2071916)),
                      median2=np.median(np.abs(tgt.z_rs28365941)), p=np.nan,
                      note="named targets median |z| at rs2071916-C and at rs28365941-C"))

    # the R567W haplotype: direction against the common haplotype for proteins moved by either
    both = df[(df.z_rs2071916.abs() >= 4) | (df.z_rs3743887.abs() >= 4)]
    same = int((np.sign(both.z_rs2071916) == np.sign(both.z_rs3743887)).sum())
    tests.append(dict(test="r567w_direction", n1=len(both), n2=same, median1=np.nan, median2=np.nan, p=np.nan,
                      note="proteins with |z| >= 4 at either variant; n with the same sign"))
    rho = pd.Series(df.z_rs2071916).corr(pd.Series(df.z_rs3743887), method="spearman")
    tests.append(dict(test="r567w_spearman", n1=len(df), n2=np.nan, median1=rho, median2=np.nan, p=np.nan,
                      note="Spearman rho of z at the two variants over the read set"))

    # panel-wide: UKB-PPP proteins whose credible set carries either PGAP6 signal (Open Targets), GPI share
    ot = pd.read_csv(RES / "ot_pqtl_sets.tsv", sep="\t")
    hit = sorted(set(ot[ot.signal.isin(["common", "R567W"])].protein))
    pan = panel.copy()
    pan["first_gene"] = pan.protein.str.split("/").str[0]
    meas = pan[pan.first_gene.isin(hit) | pan.protein.isin(hit)]
    k = int(meas.gpi.sum())
    n = len(meas)
    K, N = int(pan.gpi.sum()), len(pan)
    odds, p = fisher_exact([[k, n - k], [K - k, N - K - (n - k)]], alternative="greater")
    tests.append(dict(test="ukbppp_gpi", n1=n, n2=k, median1=K, median2=N, p=p,
                      note="proteins with either PGAP6 signal (n1), GPI among them (n2), panel GPI (median1) of "
                           "panel (median2)"))
    pd.DataFrame({"protein": hit, "gpi": [bool(pan[pan.first_gene == h].gpi.any()) for h in hit],
                  "measured_olink": [bool((pan.first_gene == h).any()) for h in hit]}).to_csv(
        RES / "ukbppp_signal_proteins.tsv", sep="\t", index=False)

    t = pd.DataFrame(tests)
    t.to_csv(RES / "tests.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(t.to_string(index=False))
    print(df.reindex(df.z_rs2071916.abs().sort_values(ascending=False).index).head(20)[
        ["protein", "gpi_any", "lee_class", "z_rs2071916", "p_rs2071916", "z_rs3743887", "z_rs28365941"]].to_string(
        index=False))
    print("missing reads:", len(sel) - len(df))


if __name__ == "__main__":
    main()
