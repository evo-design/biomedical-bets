"""Step 05: merge the step outputs into numbers.json and add the derived values quoted on the page."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES, SCREENS, dump  # noqa: E402


def load(name):
    return json.load(open(RES / name))


def main():
    s01, s02, s03, s04 = load("scan_01.json"), load("numbers_02.json"), load("numbers_03.json"), load("numbers_04.json")
    s04b = load("release_check.json")
    der = {}
    for sid, _ in SCREENS:
        d = s02[sid]
        der[f"sd_ratio_{sid}"] = round(d["sd_ratio"])
        der[f"pct_absz3_lost_{sid}"] = round(d["pct_absz3_lost"])
        der[f"pct_lost_{sid}"] = round(d["pct_lost"], 2)
        der[f"spearman_{sid}"] = round(d["spearman"], 4)
        der[f"sd_stored_{sid}"] = round(d["sd_stored"], 1)
        der[f"sd_restored_{sid}"] = round(d["sd_restored"], 3)
    der["sd_ratio_min"] = min(der[f"sd_ratio_{s}"] for s, _ in SCREENS)
    der["sd_ratio_max"] = max(der[f"sd_ratio_{s}"] for s, _ in SCREENS)
    der["pct_absz3_lost_min"] = min(der[f"pct_absz3_lost_{s}"] for s, _ in SCREENS)
    der["pct_absz3_lost_max"] = max(der[f"pct_absz3_lost_{s}"] for s, _ in SCREENS)
    der["n_absz3_restored_total"] = sum(s02[s]["n_absz3_restored"] for s, _ in SCREENS)
    der["n_absz3_stored_total"] = sum(s02[s]["n_absz3_stored"] for s, _ in SCREENS)
    der["n_lost_total"] = s02["n_lost_total"]
    der["n_lost_zhang"] = s02["2139"]["n_lost"] + s02["2140"]["n_lost"]
    der["restored_abs_min_all"] = min(s02[s]["restored_abs_min"] for s, _ in SCREENS)
    der["restored_abs_max_all"] = max(s02[s]["restored_abs_max"] for s, _ in SCREENS)
    der["n_intact_ge1_total"] = sum(s02[s]["n_intact_ge1"] for s, _ in SCREENS)
    # 2373 against the authors' files
    c = s03["2373"]
    der["v3_intact_match_pct"] = round(c["v3_intact_match_pct"], 2)
    der["orcs_intact_equals_v4_pct"] = round(c["orcs_intact_equals_v4_pct"], 2)
    # Zhang guide and gene level, both arms together
    z1, z2 = s03["zhang_cd8"], s03["zhang_nk"]
    for k in ("guide_recompute_text_n", "guide_recompute_text_match", "guide_recompute_lost_n",
              "guide_recompute_lost_match", "guide_recompute_lost_x10_match", "guide_recompute_lost_div10_match",
              "gene_median_text_n", "gene_median_text_match", "gene_mean_text_match", "gene_median_lost_n",
              "gene_median_lost_match", "guide_lfc_lost_numbers", "gene_lost_numbers",
              "gene_lost_identical_in_orcs_by_symbol", "gene_lost_identical_in_orcs_by_alias",
              "gene_lost_identical_in_orcs_by_mirna_symbol", "gene_small_numbers_in_orcs",
              "gene_small_numbers_orcs_rounded_2dp"):
        der[f"zhang_{k}"] = z1[k] + z2[k]
    der["zhang_gene_lost_identical_in_orcs_renamed"] = (der["zhang_gene_lost_identical_in_orcs_by_alias"]
                                                       + der["zhang_gene_lost_identical_in_orcs_by_mirna_symbol"])
    der["zhang_gene_lost_identical_in_orcs"] = (der["zhang_gene_lost_identical_in_orcs_by_symbol"]
                                               + der["zhang_gene_lost_identical_in_orcs_renamed"])
    der["zhang_gene_lost_not_found_in_orcs"] = len(z1["gene_lost_not_found_in_orcs"]) + len(z2["gene_lost_not_found_in_orcs"])
    der["zhang_gene_lost_identical_in_orcs_pct"] = round(100 * der["zhang_gene_lost_identical_in_orcs"]
                                                        / der["zhang_gene_lost_numbers"], 1)
    der["zhang_gene_median_text_pct"] = round(100 * der["zhang_gene_median_text_match"] / der["zhang_gene_median_text_n"], 1)
    der["zhang_gene_mean_text_pct"] = round(100 * der["zhang_gene_mean_text_match"] / der["zhang_gene_median_text_n"], 1)
    der["zhang_guide_sheet_rows"] = z1["guide_rows"]
    der["n_other_int_columns"] = s01["n_columns_any_int_ge1000"] - s01["n_signature_columns"]
    # counts shown in the figure panels
    import csv
    vals = list(csv.DictReader(open(RES / "values_2373.tsv"), delimiter="\t"))
    der["fig1b_n_intact_shown"] = sum(1 for r in vals if r["lost"] == "0" and abs(float(r["stored"])) > 1e-4)
    pairs = list(csv.DictReader(open(RES / "orcs_vs_v4_2373.tsv"), delimiter="\t"))
    der["fig1c_n_shown"] = sum(1 for r in pairs if abs(float(r["authors_v4"])) >= 0.05)
    der["fig1c_n_lost_shown"] = sum(1 for r in pairs if abs(float(r["authors_v4"])) >= 0.05 and r["lost"] == "1")
    g = list(csv.DictReader(open(RES / "guide_recompute.tsv"), delimiter="\t"))
    der["fig1d_n_shown"] = sum(1 for r in g if abs(float(r["lfc_recomputed"])) >= 0.05)
    der["fig1d_n_lost_shown"] = sum(1 for r in g if abs(float(r["lfc_recomputed"])) >= 0.05 and r["lfc_cell"] == "lost")
    ratios = sorted({round(__import__("math").log10(float(r["lfc_as_stored"]) / float(r["lfc_recomputed"])))
                     for r in g if r["lfc_cell"] == "lost"})
    der["fig1d_lost_ratio_powers_of_ten"] = ratios
    der["power_of_ten_ratios"] = sorted({10 ** k for k in ratios + s03["2373"]["orcs_lost_ratio_powers_of_ten"]})
    der["n_absz3_dropped_four_digit_total"] = sum(s02[s]["n_absz3_dropped_four_digit"] for s, _ in SCREENS)
    der["n_absz3_dropped_total"] = sum(s02[s]["n_absz3_dropped"] for s, _ in SCREENS)
    der["n_absz3_dropped_intact_total"] = der["n_absz3_dropped_total"] - der["n_absz3_dropped_four_digit_total"]
    for sid, _ in SCREENS:
        der[f"absz3_threshold_{sid}"] = round(s02[sid]["absz3_restored_min_abs_lfc"], 2)
    out = {"01_scan": s01, "02_orcs": s02, "03_sources": s03, "04_assaybench": s04, "04b_release_check": s04b,
           "derived": der}
    dump(out, A / "numbers.json")
    print(json.dumps(der, indent=1))


if __name__ == "__main__":
    main()
