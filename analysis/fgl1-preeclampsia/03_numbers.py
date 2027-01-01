"""Merge results/*.json into numbers.json, with the derived values shown on the web page.

    python3 -I analysis/fgl1-preeclampsia/03_numbers.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis" / "fgl1-preeclampsia"
fg = json.loads((A / "results/finngen.json").read_text())
ex = json.loads((A / "results/external.json").read_text())
up = ex["uniprot"]

fs, ms = fg["frameshift"], fg["missense"]
d = {
    # percentages shown on the page
    "fs_af_pct": 100 * fs["af"], "fs_af_cases_pct": 100 * fs["af_cases"], "fs_af_controls_pct": 100 * fs["af_controls"],
    "ms_af_pct": 100 * ms["af"],
    "gnomad_fs_fin_pct": 100 * ex["frameshift"]["af"]["fin"], "gnomad_fs_nfe_pct": 100 * ex["frameshift"]["af"]["nfe"],
    "gnomad_fs_eas_pct": 100 * ex["frameshift"]["af"]["eas"], "gnomad_fs_all_pct": 100 * ex["frameshift"]["af_all"],
    "gnomad_ms_fin_pct": 100 * ex["missense"]["af"]["fin"], "gnomad_ms_nfe_pct": 100 * ex["missense"]["af"]["nfe"],
    "gnomad_ms_eas_pct": 100 * ex["missense"]["af"]["eas"],
    "bbj_fs_af_pct": 100 * ex["bbj"]["frameshift"]["af"],
    "genebass_plof_p01_pct": 100 * ex["genebass"]["pLoF"]["frac_p01"],
    "susie_pip_pct": 100 * fg["susie"]["frameshift_pip"],
    # protein
    "fgl1_length": up["length"], "fbg_domain_start": up["domain_start"],
    "fbg_domain_end": up["domain_end"],
    "signal_start": up["signal_start"], "signal_end": up["signal_end"],
    "fs_codon": int(ex["frameshift"]["hgvsp"].split("Asn")[1].split("Lys")[0]),
    "ms_codon": int(ex["missense"]["hgvsp"].split("Trp")[1].split("Leu")[0]),
    # counts
    "n_pregnancy_endpoints_bonferroni": fg["pheweb"]["n_bonferroni_pregnancy"],
    "pheweb_n_endpoints": fg["pheweb"]["n_endpoints"],
    "pip_rest_of_cs": 1 - fg["susie"]["frameshift_pip"],
    # summed posterior inclusion probability of the six noncoding credible-set members
    "pip_noncoding_cs_sum": sum(m["pip"] for m in fg["susie"]["members"] if m["consequence"] != "frameshift_variant"),
    "pip_cs_total": sum(m["pip"] for m in fg["susie"]["members"]),
}
d["fin_hom_expected_pct"] = 100 * ex["frameshift"]["af"]["fin"] ** 2
d["fs_codons_lost"] = d["fgl1_length"] - d["fs_codon"]
d["fs_domain_lost_pct"] = 100 * (d["fbg_domain_end"] - d["fs_codon"]) / (d["fbg_domain_end"] - d["fbg_domain_start"] + 1)
out = {"finngen": fg, "external": ex, "derived": d}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(d, indent=1))
