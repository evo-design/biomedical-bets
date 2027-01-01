"""Step 04 (descriptive): do the affected ORCS records reach AssayBench, a benchmark built from ORCS screens, and
which ORCS column does the benchmark use for them?

Reads the AssayBench rows saved by fetch_data.sh and writes results/numbers_04.json.
"""
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ASSAYBENCH, RES, SCREENS, dump, read_orcs, to_float  # noqa: E402


def main():
    out = {}
    for sid, col in SCREENS:
        d = json.load(open(ASSAYBENCH / f"screen_{sid}.json"))
        if "num_rows_total" not in d:
            raise RuntimeError(f"unexpected AssayBench response for {sid}: {str(d)[:200]}")
        e = {"n_rows": d["num_rows_total"]}
        if d["num_rows_total"]:
            r = d["rows"][0]["row"]
            e["significance_criteria"] = r["significance_criteria"]
            e["ranking_rationale"] = r["ranking_rationale"]
            e["n_genes"] = len(r["relevance_genes"])
            e["max_abs_any_score"] = max(abs(v) for k in ("raw_scores", "relevance_scores", "combined_scores",
                                                           "unmasked_scores") for v in r[k])
            orcs = read_orcs(sid)
            fdr, lfc = {}, {}
            for x in orcs:
                fdr.setdefault(x["OFFICIAL_SYMBOL"], []).append(to_float(x["SCORE.1"]))
                lfc.setdefault(x["OFFICIAL_SYMBOL"], []).append(to_float(x[col]))
            n, eq_fdr, eq_lfc = 0, 0, 0
            for g, v in zip(r["relevance_genes"], r["raw_scores"]):
                if g not in fdr or len(fdr[g]) != 1:
                    continue
                n += 1
                eq_fdr += int(fdr[g][0] is not None and abs(fdr[g][0] - v) < 1e-9)
                eq_lfc += int(lfc[g][0] is not None and abs(lfc[g][0] - v) < 1e-9)
            e["n_single_row_genes"] = n
            e["raw_equals_orcs_score1_pct"] = 100 * eq_fdr / n
            e["raw_equals_orcs_lfc_pct"] = 100 * eq_lfc / n
            if "PTEN" in fdr and len(fdr["PTEN"]) > 1:
                i = r["relevance_genes"].index("PTEN")
                e["pten_orcs_score1"] = fdr["PTEN"]
                e["pten_raw_score"] = r["raw_scores"][i]
                e["pten_orcs_score1_mean"] = statistics.mean(fdr["PTEN"])
                e["pten_raw_equals_mean"] = abs(e["pten_raw_score"] - e["pten_orcs_score1_mean"]) < 1e-9
        out[sid] = e
        print(sid, e)
    out["n_in_assaybench"] = sum(1 for s, _ in SCREENS if out[s]["n_rows"])
    dump(out, RES / "numbers_04.json")


if __name__ == "__main__":
    main()
