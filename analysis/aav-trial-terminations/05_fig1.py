#!/usr/bin/env python3
"""Figure 1: termination of AAV gene-therapy trials outside the eye and in the eye, by route, stated reason,
sensitivity analysis and start era. Reads only results/ and numbers.json; copies fig1.png to the site folder.

    python3 -I analysis/aav-trial-terminations/05_fig1.py
"""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from common import A, FIG, RES, SITE_FIG  # noqa: E402
from figstyle import PAL, audit_text, mm_axes, new_figure, panel_letter, save, style_axes  # noqa: E402

C_OUT, C_EYE = PAL["magenta"], PAL["blue"]
C_ROUTE = {"systemic": PAL["violet"], "local_cns": PAL["sage"], "muscle": PAL["dusty"], "other_local": PAL["violet_mid"]}
REASONS = [("business", "Business", PAL["peach"]), ("administrative", "Administrative", PAL["sage_light"]),
           ("operational", "Operational", PAL["dusty"]), ("efficacy", "Efficacy", PAL["lavender"]),
           ("safety", "Safety", PAL["red"]), ("noreason", "None given", PAL["mid"])]


def ci_dot(ax, y, pct, lo, hi, color, hollow=False, size=14):
    ax.plot([lo, hi], [y, y], color=color, lw=0.8, zorder=2, solid_capstyle="butt")
    ax.scatter([pct], [y], s=size, color="white" if hollow else color, edgecolor=color, linewidth=0.8, zorder=3)


def main():
    num = json.loads((A / "numbers.json").read_text())
    con = pd.read_csv(RES / "contrasts.tsv", sep="\t").set_index("analysis")
    routes = pd.read_csv(RES / "routes.tsv", sep="\t").set_index("route")
    rc = pd.read_csv(RES / "reason_contrasts.tsv", sep="\t").set_index("analysis")
    reasons = pd.read_csv(RES / "reasons.tsv", sep="\t")
    era = pd.read_csv(RES / "era_routes.tsv", sep="\t")

    fig = new_figure(height_mm=112)
    top_y, top_h = 64, 40
    bot_y, bot_h = 10, 40

    # A: termination share by route
    ax = mm_axes(fig, 34, top_y, 30, top_h)
    style_axes(ax)
    p = con.loc["primary"]
    rows = [("Outside the eye", p.pct1, p.lo1, p.hi1, C_OUT, False)]
    for key, lab in (("systemic", "Intravenous"), ("local_cns", "Local, CNS"), ("muscle", "Muscle"),
                     ("other_local", "Other local")):
        r = routes.loc[key]
        rows.append((lab, r.pct, r.lo, r.hi, C_ROUTE[key], False))
    rows.append(("Eye", p.pct2, p.lo2, p.hi2, C_EYE, False))
    g = con.loc["ocular_without_GT005"]
    rows.append(("Eye, without GT005", g.pct2, g.lo2, g.hi2, C_EYE, True))
    ys = np.arange(len(rows))[::-1]
    for y, (lab, pct, lo, hi, c, hollow) in zip(ys, rows):
        ci_dot(ax, y, pct, lo, hi, c, hollow)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(-2, 64)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel("Closed trials terminated (%)")
    ax.axvline(p.pct2, color=PAL["light"], lw=0.6, zorder=0)
    panel_letter(fig, ax, "A", dx_mm=-31)

    # B: stated reasons (counts)
    ax = mm_axes(fig, 82, top_y, 24, top_h)
    style_axes(ax)
    piv = reasons.pivot(index="reason", columns="group", values="n")
    piv.loc["noreason"] = piv.loc["unspecified"] + piv.loc["none"]
    for x, grp in ((0, "non_ocular"), (1, "ocular")):
        bottom = 0
        for key, lab, c in REASONS:
            v = int(piv.loc[key, grp])
            if v:
                ax.bar(x, v, bottom=bottom, width=0.62, color=c, edgecolor="white", linewidth=0.4, zorder=2)
            bottom += v
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Outside\nthe eye", "Eye"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("Terminated trials")
    ax.set_yticks([0, 10, 20, 30, 40])
    handles = [__import__("matplotlib.patches", fromlist=["Patch"]).Patch(facecolor=c, edgecolor="none", label=lab)
               for key, lab, c in REASONS][::-1]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.98, 1.0), fontsize=6)
    panel_letter(fig, ax, "B", dx_mm=-12)

    # C: reason-specific termination share per closed trial
    ax = mm_axes(fig, 143, top_y, 26, top_h)
    style_axes(ax, grid=True)
    cats = [("clinical_safety_or_efficacy", "Safety or\nefficacy"),
            ("business_administrative_operational", "Business,\nadministrative,\nor operational")]
    for i, (key, lab) in enumerate(cats):
        r = rc.loc[key]
        for dx, (pct, lo, hi, c) in ((-0.17, (r.pct1, r.lo1, r.hi1, C_OUT)), (0.17, (r.pct2, r.lo2, r.hi2, C_EYE))):
            ax.plot([i + dx, i + dx], [lo, hi], color=c, lw=0.8, zorder=2)
            ax.scatter([i + dx], [pct], s=14, color=c, zorder=3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([c[1] for c in cats])
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(0, 40)  # headroom so the legend clears the top of the highest interval
    ax.set_ylabel("Closed trials terminated (%)")
    ax.scatter([], [], s=14, color=C_OUT, label="Outside the eye")
    ax.scatter([], [], s=14, color=C_EYE, label="Eye")
    ax.legend(loc="upper left", fontsize=6, handletextpad=0.1)
    panel_letter(fig, ax, "C", dx_mm=-11)

    # D: odds ratios across analyses (log scale)
    ax = mm_axes(fig, 52, bot_y, 52, bot_h)
    style_axes(ax)
    s = num["stratified"]
    lab_rows = [("Primary", "primary"), ("With follow-up records", "with_followup_records"),
                ("Without administrative stops", "drop_administrative_stops"),
                ("Without infectious disease", "no_infectious_disease"), ("Industry sponsors", "industry_sponsor_only"),
                ("Started 2015 or later", "start_2015_or_later"),
                ("Withdrawn, suspended as stopped", "stopped_incl_withdrawn_suspended"),
                ("Unknown status as terminated", "unknown_counted_as_terminated")]
    vals = [(lab, con.loc[k].or_cmle, con.loc[k].or_lo, con.loc[k].or_hi) for lab, k in lab_rows]
    vals.insert(1, ("Stratified (sponsor, phase, era)", s["mh_or"], s["mh_lo"], s["mh_hi"]))
    ys = np.arange(len(vals))[::-1]
    for y, (lab, o, lo, hi) in zip(ys, vals):
        c = C_OUT if lab == "Primary" else PAL["ink2"]
        ax.plot([lo, hi], [y, y], color=c, lw=0.8, zorder=2)
        ax.scatter([o], [y], s=14, color=c, zorder=3, marker="D" if lab.startswith("Stratified") else "o")
    ax.set_xscale("log")
    ax.set_xlim(0.5, 40)
    ax.set_xticks([0.5, 1, 2, 5, 10, 20, 40])
    ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "40"])
    ax.minorticks_off()
    ax.axvline(1, color=PAL["mid"], lw=0.6, zorder=0)
    ax.set_yticks(ys)
    ax.set_yticklabels([v[0] for v in vals])
    ax.set_ylim(-0.6, len(vals) - 0.4)
    ax.set_xlabel("Odds ratio, outside the eye against eye")
    panel_letter(fig, ax, "D", dx_mm=-49)

    # E: by start era
    ax = mm_axes(fig, 122, bot_y, 47, bot_h)
    style_axes(ax, grid=True)
    eras = ["before2015", "2015_2019", "2020on"]
    for grp, c, dx, lab in (("systemic", C_ROUTE["systemic"], -0.16, "Intravenous"),
                            ("local", C_ROUTE["local_cns"], 0.0, "Local, outside the eye"),
                            ("ocular", C_EYE, 0.16, "Eye")):
        sub = era[era.group == grp].set_index("era").loc[eras]
        xs = np.arange(3) + dx
        ax.plot(xs, sub.pct, color=c, lw=0.7, zorder=2)
        for x, (_, r) in zip(xs, sub.iterrows()):
            ax.plot([x, x], [r.lo, r.hi], color=c, lw=0.6, zorder=2, alpha=0.7)
        ax.scatter(xs, sub.pct, s=12, color=c, zorder=3, label=lab)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Before 2015", "2015–2019", "2020 on"])
    ax.set_xlabel("Trial start")
    ax.set_ylabel("Closed trials terminated (%)")
    ax.set_ylim(-3, 90)
    ax.set_yticks([0, 20, 40, 60, 80])
    ax.set_xlim(-0.45, 2.45)
    ax.legend(loc="upper left", bbox_to_anchor=(0.16, 1.04), fontsize=6, ncol=1)
    panel_letter(fig, ax, "E", dx_mm=-11)

    audit_text(fig)
    FIG.mkdir(parents=True, exist_ok=True)
    save(fig, str(FIG / "fig1"))
    SITE_FIG.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(FIG / "fig1.png", SITE_FIG / "fig1.png")
    print("wrote", FIG / "fig1.png")


if __name__ == "__main__":
    main()
