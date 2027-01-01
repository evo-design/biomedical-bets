"""Step 01: scan every human BioGRID-ORCS 2.0.19 screen file for score columns whose values lost their decimal point.

For each score column (SCORE.1 to SCORE.5) of each screen, the values are read as written in the file. A column carries
the decimal-loss signature when
  - at least 3 values are integer-valued with magnitude >= 1000 and 4 to 6 digits (candidate lost decimals),
  - most of the remaining values (|x| < 100) are written with 3 or more decimals (a decimal-valued column),
  - at least 10 of those values lie in [0.5, 1), and
  - none of them reaches magnitude 1 with 3 or more decimals (intact values stop at 1).
A looser rule (at least 3 such integers in a column whose median magnitude is below 5 and whose remaining values are
mostly written with 3 or more decimals) is reported as a sensitivity check.

Writes results/orcs_scan.tsv (one row per screen and column) and results/scan_01.json.
Usage: python3 analysis/orcs-decimal-loss/01_scan_orcs.py [max_files]   (max_files only for a quick test)
"""
import statistics
import sys

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from common import INT_RE, ORCS_DIR, ORCS_INDEX, ORCS_REL, RES, dump, write_tsv


def ndec(s):
    s = s.lstrip("-")
    if "e" in s.lower() or "." not in s:
        return 0
    return len(s.split(".")[1])


def load_index():
    idx = {}
    with open(ORCS_INDEX) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            idx[d["#SCREEN_ID"]] = d
    return idx


def main():
    max_files = int(sys.argv[1]) if len(sys.argv) > 1 else None
    idx = load_index()
    files = sorted(ORCS_DIR.glob(f"BIOGRID-ORCS-SCREEN_*-{ORCS_REL}.screen.tab.txt"),
                   key=lambda p: int(p.name.split("_")[1].split("-")[0]))
    if max_files:
        files = files[:max_files]
    if not files:
        raise RuntimeError(f"no screen files in {ORCS_DIR}")
    out = []
    n_cols = 0
    for fn in files:
        sid = fn.name.split("_")[1].split("-")[0]
        meta = idx.get(sid)
        if meta is None:
            raise RuntimeError(f"screen {sid} is not in the index")
        with open(fn) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ci = [(c, hdr.index(c)) for c in hdr if c.startswith("SCORE.")]
            vals = {c: [] for c, _ in ci}
            for line in fh:
                x = line.rstrip("\n").split("\t")
                for c, i in ci:
                    s = x[i].strip() if i < len(x) else ""
                    if s in ("", "-"):
                        continue
                    try:
                        v = float(s)
                    except ValueError:
                        continue
                    if v != v or v in (float("inf"), float("-inf")):
                        continue
                    vals[c].append((v, s))
        for c, vs in vals.items():
            if not vs:
                continue
            n_cols += 1
            big = [(v, s) for v, s in vs if abs(v) >= 1000 and INT_RE.match(s)]
            nimp = sum(1 for v, s in big if 4 <= len(s.lstrip("-").split(".")[0]) <= 6)
            surv = [(v, s) for v, s in vs if abs(v) < 100]
            nd3 = sum(1 for v, s in surv if ndec(s) >= 3)
            frac = nd3 / len(surv) if surv else 0.0
            n05 = sum(1 for v, s in surv if 0.5 <= abs(v) < 1 and ndec(s) >= 3)
            nge1d3 = sum(1 for v, s in surv if abs(v) >= 1 and ndec(s) >= 3)
            nge1 = sum(1 for v, s in surv if abs(v) >= 1)
            med = statistics.median(abs(v) for v, s in vs)
            sig = int(len(big) >= 3 and frac > 0.5 and n05 >= 10 and nge1d3 == 0 and nimp == len(big))
            loose = int(len(big) >= 3 and med < 5 and frac > 0.5)
            if big or sig or loose:
                out.append([int(sid), c, meta.get(c + "_TYPE", ""), meta.get("AUTHOR", ""), meta.get("SOURCE_ID", ""),
                            len(vs), len(big), nimp, min((v for v, s in big), default=""),
                            max((v for v, s in big), default=""), round(med, 6), round(frac, 4), n05, nge1, nge1d3,
                            sig, loose])
    out.sort(key=lambda r: (r[0], r[1]))
    write_tsv(RES / "orcs_scan.tsv",
              ["screen", "column", "score_type", "author", "pubmed", "n_numeric", "n_int_ge1000", "n_int_4to6_digits",
               "int_min", "int_max", "median_abs", "frac_rest_3plus_decimals", "n_rest_0.5_to_1", "n_rest_ge1",
               "n_rest_ge1_3plus_decimals", "signature", "loose_rule"], out)
    sig = [r for r in out if r[15]]
    loose = [r for r in out if r[16]]
    res = {
        "n_screen_files": len(files),
        "n_score_columns": n_cols,
        "n_columns_any_int_ge1000": len(out),
        "n_signature_columns": len(sig),
        "signature_columns": [f"{r[0]} {r[1]} ({r[6]})" for r in sig],
        "n_signature_screens": len({r[0] for r in sig}),
        "n_signature_papers": len({r[4] for r in sig}),
        "n_loose_columns": len(loose),
        "loose_columns": [f"{r[0]} {r[1]} {r[2]} ({r[6]})" for r in loose],
    }
    if max_files:
        print(res)
        return
    dump(res, RES / "scan_01.json")
    print(res)


if __name__ == "__main__":
    main()
