"""Read the median and quartile lines that the plotting software drew inside each violin of Fig. 6B, 6C, 6E and 6F,
and ask how many plotted values they were computed from.

Lines: within each violin's horizontal extent (from its navy outline), rows where many pixels are neutral dark (the
black dashed median and dotted quartile lines, as opposed to the navy outline and the red marks) are grouped into
lines and mapped to data units with the axis calibration of 02_digitize.py. Only lines strictly inside the violin's
vertical extent are kept (this drops the P value text above the violins and the x axis below).

Test: GraphPad Prism draws quartiles as the (n+1)p order statistics. Each detected line is matched to the nearest
Prism quartile of all plotted marks; the largest absolute gap between the lines and those quartiles is computed for
all marks and for every subset with one mark left out. If the full set fits and no subset of n-1 marks fits as well, the lines were computed
from all n plotted values.

Writes results/violin_lines.tsv, results/violin_dropone.tsv and results/violin_dropone_gaps.tsv (one row per subset).
"""
import numpy as np
import pandas as pd

from common import PANELS, RES, load_rgb, prism_quartiles

cal = pd.read_csv(RES / "axis_calibration.tsv", sep="\t").set_index("panel")
marks = pd.read_csv(RES / "marks.tsv", sep="\t")
im = load_rgb("fig6")
R, G, B = im[..., 0], im[..., 1], im[..., 2]
neutral = ((R + G + B) / 3 < 110) & (np.abs(R - B) < 30) & (np.abs(R - G) < 30)
navy = (B > 60) & (B - np.maximum(R, G) > 50) & (R < 90)

line_rows, drop_rows, gap_rows = [], [], []
for p in ("6B", "6C", "6E", "6F"):
    x0, x1, y0, y1 = PANELS[p]["box"]
    ax, base = int(cal.loc[p, "y_axis_col"]), int(cal.loc[p, "x_axis_row"])
    nv = navy[y0:base - 2, ax + 5:x1]
    cols = np.where(nv.sum(0) > 0)[0]
    gap = int(np.argmax(np.diff(cols)))
    spans = {"Rec": (cols[0], cols[gap]), "Non-rec": (cols[gap + 1], cols[-1])}
    for g, (c0, c1) in spans.items():
        vx0, vx1 = ax + 5 + c0, ax + 5 + c1
        sub = neutral[y0:base - 3, vx0 + 4: vx1 - 3]
        cnt = sub.sum(1)
        thr = max(6, 0.12 * sub.shape[1])
        rows = np.where(cnt >= thr)[0]
        groups, cur = [], [rows[0]]
        for r in rows[1:]:
            if r - cur[-1] <= 2:
                cur.append(r)
            else:
                groups.append(cur)
                cur = [r]
        groups.append(cur)
        v = marks[(marks.panel == p) & (marks.group == g)].y_value.values
        outline = np.where(navy[y0:base - 2, vx0:vx1 + 1].any(1))[0]
        vtop, vbot = y0 + outline.min(), y0 + outline.max()
        for gg in groups:
            yc = y0 + float(np.average(gg, weights=cnt[gg]))
            val = cal.loc[p, "y_slope"] * yc + cal.loc[p, "y_intercept"]
            if vtop + 3 < yc < vbot - 3:
                line_rows.append(dict(panel=p, group=g, y_px=round(yc, 2), value=round(val, 4),
                                      dark_fraction=round(float(cnt[gg].max()) / sub.shape[1], 3)))
        found = sorted(r["value"] for r in line_rows if r["panel"] == p and r["group"] == g)
        q = prism_quartiles(v)
        row = dict(panel=p, group=g, n_marks=len(v), lines=";".join(f"{x:.4f}" for x in found),
                   q1=round(q[0], 4), median=round(q[1], 4), q3=round(q[2], 4), n_lines=len(found))
        # match each detected line to the nearest Prism quartile of all marks (0 = Q1, 1 = median, 2 = Q3)
        L = np.array(found)
        idx = np.array([int(np.argmin(np.abs(q - x))) for x in L])
        full = float(np.max(np.abs(q[idx] - L)))
        drops = np.array([np.max(np.abs(prism_quartiles(np.delete(v, i))[idx] - L)) for i in range(len(v))])
        row.update(which=";".join(["Q1", "median", "Q3"][i] for i in idx), full_max_gap=round(full, 5),
                   dropone_min_gap=round(float(drops.min()), 5), dropone_median_gap=round(float(np.median(drops)), 5),
                   dropone_as_good=int((drops <= full).sum()), dropone_within_0p03=int((drops <= 0.03).sum()))
        drop_rows.append(row)
        gap_rows.append(dict(panel=p, group=g, left_out="none", max_gap=round(full, 6)))
        for i in np.argsort(v):
            gap_rows.append(dict(panel=p, group=g, left_out=f"{v[i]:.4f}", max_gap=round(float(drops[i]), 6)))

pd.DataFrame(line_rows).to_csv(RES / "violin_lines.tsv", sep="\t", index=False)
pd.DataFrame(gap_rows).to_csv(RES / "violin_dropone_gaps.tsv", sep="\t", index=False)
D = pd.DataFrame(drop_rows)
D.to_csv(RES / "violin_dropone.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(D.to_string(index=False))
