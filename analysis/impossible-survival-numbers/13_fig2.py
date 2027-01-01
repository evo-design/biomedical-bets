#!/usr/bin/env python3
"""Figure 2: what the flags were on reading, how common errors are, and how long they have stood.

(A, B) Validation-split records flagged by each rule of the first two tiers, by the adjudicated category of that
       rule's flags in the record (cancer frame in A, other conditions in B). A record flagged by two rules appears
       in both rows.
(C)    Records with a figure impossible as printed (a), or impossible or inconsistent with the printed analysis
       (a or b), per 1,000 screenable validation records: flagged and confirmed (Wilson 95% intervals); estimated
       among records without a flag from the open reading (Clopper-Pearson 95% intervals scaled to the unflagged
       records); and all records (the two, plus records flagged only by a third-tier rule and confirmed).
(D)    For every validation record with a confirmed figure, the years from the last update (the figure has stood at
       least this long) to the first posting of results (at most this long), up to the data timestamp.

Inputs: results/adjudication_summary.json, results/consequence_records.tsv.
Outputs: figures/fig2.png and fig2.pdf, and a copy of the PNG in site/assets/figures/<slug>/.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from figstyle import PAL, SEQ_BLUE, INK, new_figure, mm_axes, style_axes, panel_letter, save, audit_text  # noqa: E402

from common import A, RES  # noqa: E402

SITE = Path(__file__).resolve().parents[2] / "site" / "assets" / "figures" / A.name
RULES = [("range", "Range"), ("grid", "Exact grid"), ("monotone", "Monotonicity"), ("interval", "Own interval"),
         ("greenwood", "Greenwood floor"), ("hr_info", "Cox information"), ("unit", "Unit"),
         ("fraction", "Count and percentage"), ("copy", "Copied cells")]
CAT_COL = {"a": SEQ_BLUE[6], "b": SEQ_BLUE[3], "c": PAL["mid2"]}
CAT_LABEL = {"a": "Impossible as printed", "b": "Inconsistent with the printed analysis", "c": "Explained or possible"}
FRAME_COL = {"primary": PAL["blue"], "secondary": PAL["magenta"]}


def tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def rule_panel(ax, by_rule, xmax):
    rows = [(k, lab) for k, lab in RULES if k in by_rule]
    for y, (k, lab) in enumerate(rows):
        r = by_rule[k]
        a, ab, n = r["a"]["k"], r["ab"]["k"], r["records"]
        left = 0
        for cat, w in (("a", a), ("b", ab - a), ("c", n - ab)):
            if w:
                ax.barh(y, w, left=left, height=0.62, color=CAT_COL[cat], lw=0, zorder=2)
                left += w
        ax.text(n + xmax * 0.015, y, str(n), va="center", ha="left", fontsize=5.5)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([lab for _, lab in rows])
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_xlim(0, xmax)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Flagged records")


def main():
    adj = json.loads((RES / "adjudication_summary.json").read_text())
    cons = [r for r in tsv(RES / "consequence_records.tsv") if r["set"] == "validation"]

    fig = new_figure(height_mm=60)
    xmax = max(r["records"] for fr in ("primary", "secondary") for r in adj["ppv"][fr]["by_rule"].values()) * 1.15

    # ------------------------------------------------------------------ A, B: adjudicated categories by rule
    axa = style_axes(mm_axes(fig, 25, 16, 26, 36))
    rule_panel(axa, adj["ppv"]["primary"]["by_rule"], xmax)
    axa.set_title("Cancer", fontsize=7, loc="left", pad=2)
    panel_letter(fig, axa, "A", dx_mm=-23, dy_mm=2.5)
    axb = style_axes(mm_axes(fig, 77, 16, 26, 36))
    rule_panel(axb, adj["ppv"]["secondary"]["by_rule"], xmax)
    axb.set_title("Other conditions", fontsize=7, loc="left", pad=2)
    panel_letter(fig, axb, "B", dx_mm=-23, dy_mm=2.5)
    handles = [plt_patch(CAT_COL[c]) for c in ("a", "b", "c")]
    fig.legend(handles, [CAT_LABEL[c] for c in ("a", "b", "c")], loc="lower left", bbox_to_anchor=(0.01, 0.0),
               ncol=3, fontsize=5.5, frameon=False, handlelength=0.9, columnspacing=1.0)

    # ------------------------------------------------------------------ C: records per 1,000 screenable records
    axc = style_axes(mm_axes(fig, 117, 16, 20, 36))
    rows, labels = [], []
    for fr in ("primary", "secondary"):
        o = adj["open_reading"][fr]["estimate"]
        n = adj["rates"][fr]["screenable"]
        for lab in ("Flagged", "Not flagged", "All"):
            pts = []
            for key in ("a", "ab"):
                if lab == "Flagged":
                    r = adj["rates"][fr][key]
                    pts.append((1000 * r["p"], [1000 * x for x in r["ci"]]))
                else:
                    v = o[key]["missed_rate" if lab == "Not flagged" else "total_rate"]
                    pts.append((1000 * v[0], [1000 * v[1], 1000 * v[2]]))
            rows.append((fr, pts))
            labels.append(lab)
    for y, (fr, pts) in enumerate(rows):
        for (p_, ci), dy, filled in zip(pts, (-0.17, 0.17), (True, False)):
            axc.plot(ci, [y + dy] * 2, color=FRAME_COL[fr], lw=0.8, zorder=2, solid_capstyle="butt")
            axc.plot([p_], [y + dy], "o", ms=3.0, zorder=3, color=FRAME_COL[fr],
                     mfc=FRAME_COL[fr] if filled else "white", mec=FRAME_COL[fr] if not filled else "white",
                     mew=0.8 if not filled else 0.4)
    axc.set_yticks(range(len(rows)))
    axc.set_yticklabels(labels)
    axc.set_ylim(len(rows) - 0.4, -0.6)
    axc.axhline(2.5, color=PAL["light"], lw=0.5, zorder=0)
    for y0, name in ((-0.45, "Cancer"), (2.62, "Other conditions")):
        axc.text(248, y0, name, ha="right", va="top", fontsize=6)
    axc.tick_params(axis="y", length=0)
    axc.spines["left"].set_visible(False)
    axc.set_xlim(0, 250)
    axc.set_xlabel("Records per 1,000")
    from matplotlib.lines import Line2D
    axc.legend([Line2D([], [], marker="o", ls="", color=PAL["ink2"], ms=3.0, mec="white", mew=0.4),
                Line2D([], [], marker="o", ls="", mfc="white", mec=PAL["ink2"], ms=3.0, mew=0.8)],
               ["Impossible", "Impossible or inconsistent"], loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=1,
               fontsize=5.5, borderaxespad=0.1,
               frameon=False, handletextpad=0.1, columnspacing=0.8)
    panel_letter(fig, axc, "C", dx_mm=-18, dy_mm=2.5)

    # ------------------------------------------------------------------ D: years standing
    axd = style_axes(mm_axes(fig, 146, 16, 23, 36))
    cons.sort(key=lambda r: (r["frame"] != "primary", -float(r["years_since_results"])))
    for y, r in enumerate(cons):
        lo, hi = float(r["years_since_last_update"]), float(r["years_since_results"])
        col = FRAME_COL[r["frame"]]
        axd.plot([lo, hi], [y, y], color=col, lw=0.8, zorder=2, solid_capstyle="butt")
        axd.plot([hi], [y], "o", ms=2.0, color=col, mec="none", zorder=3)
        axd.plot([lo], [y], "o", ms=2.0, mfc="white", mec=col, mew=0.5, zorder=3)
    axd.set_ylim(len(cons) - 0.3, -0.7)
    axd.set_yticks([])
    axd.spines["left"].set_visible(False)
    axd.set_xlim(left=0)
    axd.set_xlabel("Years")
    axd.legend([Line2D([], [], marker="o", ls="", mfc="white", mec=PAL["ink2"], ms=2.4),
                Line2D([], [], marker="o", ls="", color=PAL["ink2"], mec="none", ms=2.4)],
               ["Since last update", "Since results posted"], loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1,
               fontsize=5.5, frameon=False, handletextpad=0.1, borderaxespad=0.1)
    n_p = sum(r["frame"] == "primary" for r in cons)
    axd.axhline(n_p - 0.5, color=PAL["light"], lw=0.5, zorder=0)
    xr = axd.get_xlim()[1]
    axd.text(xr, n_p - 1.5, "Cancer", ha="right", va="bottom", fontsize=6)
    axd.text(xr, len(cons) - 0.8, "Other conditions", ha="right", va="bottom", fontsize=6)
    panel_letter(fig, axd, "D", dx_mm=-6, dy_mm=2.5)

    audit_text(fig)
    save(fig, str(A / "figures" / "fig2"))
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(A / "figures" / "fig2.png", SITE / "fig2.png")


def plt_patch(color):
    from matplotlib.patches import Patch
    return Patch(color=color, lw=0)


if __name__ == "__main__":
    main()
