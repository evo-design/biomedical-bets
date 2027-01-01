"""Step 02: the three affected ORCS records (2373, 2139, 2140), values as stored against values with the decimal restored.

For each record's log2 fold-change column: how many values lost their decimal point, what the intact values look like,
and what restoring the decimal changes for rank-based uses (Spearman correlation, top-20 genes) and for
magnitude-based uses (mean, standard deviation, genes with |z| > 3 after z-scoring the column). Also the internal
consistency of the signs with MAGeCK's negative score, and the duplicate PTEN row of record 2373.

Writes results/screen_summary.tsv, results/affected_genes.tsv, results/values_<screen>.tsv (for the figures) and
results/numbers_02.json.
"""
import statistics
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LABEL, ORCS_INDEX, RES, SCREENS, dump, is_lost, ndigits, read_orcs, restore, to_float, write_tsv  # noqa: E402


def rank_within_direction(values, v):
    """1 = most extreme in its own direction (most negative for v < 0, most positive for v >= 0)."""
    if v < 0:
        return int((values < v).sum()) + 1
    return int((values > v).sum()) + 1


def index_rows():
    out = {}
    with open(ORCS_INDEX) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            out[d["#SCREEN_ID"]] = d
    return out


def main():
    idx = index_rows()
    nums, summary, genes = {}, [], []
    for sid, col in SCREENS:
        meta = idx[sid]
        if meta[col + "_TYPE"] != "Log2FC":
            raise RuntimeError(f"{sid} {col} is typed {meta[col + '_TYPE']!r}, expected Log2FC")
        rows = read_orcs(sid)
        neg_col = "SCORE.3" if sid == "2373" else "SCORE.1"       # MAGeCK negative score
        assert meta[neg_col + "_TYPE"] == "MAGeCK neg score", (sid, meta[neg_col + "_TYPE"])
        recs = []
        for r in rows:
            v = to_float(r[col])
            if v is None:
                continue
            recs.append((r["OFFICIAL_SYMBOL"], r[col], v, to_float(r[neg_col]), r["HIT"]))
        n_rows = len(rows)
        sym = [x[0] for x in recs]
        raw = np.array([x[2] for x in recs])
        cor = np.array([restore(v) for v in raw])
        lost = np.array([is_lost(v) for v in raw])
        n = len(raw)
        n_lost = int(lost.sum())
        intact = np.abs(raw[~lost])
        restored_abs = np.abs(cor[lost])
        d = {}
        d["n_rows"] = n_rows
        d["n_numeric"] = n
        d["n_missing"] = n_rows - n
        d["n_abs_gt_100"] = int((np.abs(raw) > 100).sum())
        d["n_lost"] = n_lost
        d["pct_lost"] = 100 * n_lost / n
        d["n_hits"] = int(meta["NUMBER_OF_HITS"])
        d["median_stored"] = float(np.median(raw))
        imax, imin = int(np.argmax(raw)), int(np.argmin(raw))
        d["max_stored"], d["max_gene"] = float(raw[imax]), sym[imax]
        d["min_stored"], d["min_gene"] = float(raw[imin]), sym[imin]
        d["lost_int_min"] = float(np.abs(raw[lost]).min())
        d["lost_int_max"] = float(np.abs(raw[lost]).max())
        d["restored_abs_min"] = float(restored_abs.min())
        d["restored_abs_max"] = float(restored_abs.max())
        d["n_lost_neg"] = int((raw[lost] < 0).sum())
        d["n_lost_pos"] = int((raw[lost] > 0).sum())
        d["n_lost_5_digits"] = int(sum(ndigits(v) == 5 for v in raw[lost]))
        d["n_lost_4_digits"] = int(sum(ndigits(v) == 4 for v in raw[lost]))
        d["n_lost_lead_1"] = int(sum(str(int(abs(v)))[0] == "1" for v in raw[lost]))
        d["n_intact_05_1"] = int(((intact >= 0.5) & (intact < 1)).sum())
        d["n_intact_ge1"] = int((intact >= 1).sum())
        d["intact_ge1"] = sorted(f"{sym[i]} {recs[i][1]}" for i in np.where(~lost)[0] if abs(raw[i]) >= 1)
        d["intact_abs_max"] = float(intact.max())
        # rank-based uses
        d["spearman"] = float(stats.spearmanr(raw, cor).statistic)
        d["pearson"] = float(np.corrcoef(raw, cor)[0, 1])
        order_r_neg, order_c_neg = np.argsort(raw, kind="stable"), np.argsort(cor, kind="stable")
        order_r_pos, order_c_pos = np.argsort(-raw, kind="stable"), np.argsort(-cor, kind="stable")
        for k in (20, 100):
            d[f"top{k}_neg_overlap"] = len(set(order_r_neg[:k]) & set(order_c_neg[:k]))
            d[f"top{k}_pos_overlap"] = len(set(order_r_pos[:k]) & set(order_c_pos[:k]))
        d["n_abs_ge1_stored"] = int((np.abs(raw) >= 1).sum())
        d["n_abs_ge1_restored"] = int((np.abs(cor) >= 1).sum())
        # magnitude-based uses (population SD, as a z-score of the column would use)
        d["mean_stored"], d["mean_restored"] = float(raw.mean()), float(cor.mean())
        d["sd_stored"], d["sd_restored"] = float(raw.std()), float(cor.std())
        d["sd_ratio"] = d["sd_stored"] / d["sd_restored"]
        zr, zc = (raw - raw.mean()) / raw.std(), (cor - cor.mean()) / cor.std()
        hit_r, hit_c = set(np.where(np.abs(zr) > 3)[0]), set(np.where(np.abs(zc) > 3)[0])
        d["n_absz3_stored"], d["n_absz3_restored"] = len(hit_r), len(hit_c)
        d["absz3_stored_subset_of_restored"] = hit_r <= hit_c
        d["pct_absz3_lost"] = 100 * (1 - len(hit_r) / len(hit_c))
        # robust alternative: median and MAD
        mad_r = float(np.median(np.abs(raw - np.median(raw))))
        mad_c = float(np.median(np.abs(cor - np.median(cor))))
        d["mad_ratio"] = mad_r / mad_c
        rz_r = (raw - np.median(raw)) / (1.4826 * mad_r)
        rz_c = (cor - np.median(cor)) / (1.4826 * mad_c)
        rset_r, rset_c = set(np.where(np.abs(rz_r) > 3)[0]), set(np.where(np.abs(rz_c) > 3)[0])
        d["n_robustz3_stored"], d["n_robustz3_restored"] = len(rset_r), len(rset_c)
        d["robustz3_sets_identical"] = rset_r == rset_c
        # the |LFC| above which a gene passes |z| > 3 in the restored column (smallest |restored| among passing genes)
        d["absz3_restored_min_abs_lfc"] = float(np.abs(cor[list(hit_c)]).min())
        d["absz3_lost_min_abs_lfc"] = float(np.abs(cor[list(hit_c - hit_r)]).min())
        d["absz3_lost_max_abs_lfc"] = float(np.abs(cor[list(hit_c - hit_r)]).max())
        dropped = hit_c - hit_r
        d["n_absz3_dropped"] = len(dropped)
        d["n_absz3_dropped_intact_below1"] = sum(1 for i in dropped if not lost[i] and abs(cor[i]) < 1)
        d["n_absz3_dropped_four_digit"] = sum(1 for i in dropped if lost[i] and ndigits(raw[i]) == 4)
        d["n_four_digit_all_dropped"] = sum(1 for i in np.where(lost)[0] if ndigits(raw[i]) == 4) == d["n_absz3_dropped_four_digit"]
        # sign check against MAGeCK's negative score among the affected genes (negative LFC -> low neg score)
        neg_s = [recs[i][3] for i in np.where(lost & (raw < 0))[0] if recs[i][3] is not None]
        pos_s = [recs[i][3] for i in np.where(lost & (raw > 0))[0] if recs[i][3] is not None]
        if neg_s and pos_s:
            d["lost_negscore_median_neg"] = float(statistics.median(neg_s))
            d["lost_negscore_median_pos"] = float(statistics.median(pos_s))
            d["lost_negscore_mw_p"] = float(stats.mannwhitneyu(neg_s, pos_s, alternative="less").pvalue)
        rl, cl = raw, cor
        for i in np.where(lost)[0]:
            genes.append([sid, sym[i], recs[i][1], f"{cor[i]:.4f}", ndigits(raw[i]),
                          rank_within_direction(rl, raw[i]), rank_within_direction(cl, cor[i]), recs[i][4]])
        # per-gene values for the figures
        write_tsv(RES / f"values_{sid}.tsv", ["gene", "stored", "restored", "lost"],
                  [[sym[i], repr(float(raw[i])), repr(float(cor[i])), int(lost[i])] for i in range(n)])
        if sid == "2373":
            pten = [r for r in rows if r["OFFICIAL_SYMBOL"] == "PTEN"]
            d["pten_rows"] = [[r["SCORE.1"], r["SCORE.2"], r["SCORE.3"], r["HIT"]] for r in pten]
            s3 = [to_float(r["SCORE.3"]) for r in rows]
            d["n_score3_gt1"] = sum(1 for v in s3 if v is not None and v > 1)
            d["score3_max"] = max(v for v in s3 if v is not None)
            d["hit_genes"] = sorted(r["OFFICIAL_SYMBOL"] for r in rows if r["HIT"] == "YES")
        nums[sid] = d
        summary.append([sid, col, LABEL[sid], n, n_lost, f"{d['restored_abs_min']:.4f}", f"{d['restored_abs_max']:.4f}",
                        d["n_intact_05_1"], d["n_intact_ge1"], f"{d['spearman']:.8f}", f"{d['sd_stored']:.2f}",
                        f"{d['sd_restored']:.4f}", f"{d['sd_ratio']:.0f}", d["n_absz3_stored"], d["n_absz3_restored"],
                        d["top20_neg_overlap"], d["top20_pos_overlap"]])
        print(sid, {k: v for k, v in d.items() if not isinstance(v, list)})
    genes.sort(key=lambda r: (r[0], r[1]))
    write_tsv(RES / "screen_summary.tsv",
              ["screen", "column", "source", "n_numeric", "n_decimal_lost", "restored_abs_min", "restored_abs_max",
               "intact_abs_0.5_to_1", "intact_abs_ge1", "spearman_stored_vs_restored", "sd_stored", "sd_restored",
               "sd_ratio", "n_absz_gt3_stored", "n_absz_gt3_restored", "top20_overlap_neg", "top20_overlap_pos"], summary)
    write_tsv(RES / "affected_genes.tsv",
              ["screen", "gene", "stored", "restored", "digits", "rank_within_direction_stored",
               "rank_within_direction_restored", "orcs_hit"], genes)
    g = {(r[0], r[1]): r for r in genes}
    nums["wdr82_rank_stored"], nums["wdr82_rank_restored"] = g[("2373", "WDR82")][5], g[("2373", "WDR82")][6]
    nums["prdx6_rank_stored"], nums["prdx6_rank_restored"] = g[("2373", "PRDX6")][5], g[("2373", "PRDX6")][6]
    nums["txn_rank_stored"], nums["txn_rank_restored"] = g[("2373", "TXN")][5], g[("2373", "TXN")][6]
    nums["n_lost_total"] = sum(nums[s]["n_lost"] for s, _ in SCREENS)
    dump(nums, RES / "numbers_02.json")


if __name__ == "__main__":
    main()
