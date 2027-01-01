"""Figure 2: the legacy names recur in published records, one protein can appear twice, and the names change which
protein looks actionable. Reads results/ and numbers.json only; writes figures/fig2.{pdf,png} and the site copy."""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CONFLICT, FIG, HERE, RES, SITE, read_tsv  # noqa: E402
from figstyle import PAL, new_figure, mm_axes, style_axes, panel_letter, save, audit_text, gene  # noqa: E402

num = json.load(open(HERE / "numbers.json"))
papers = read_tsv(RES / "papers.tsv")
docs = read_tsv(RES / "documents.tsv")
pairs = read_tsv(RES / "paired_estimates.tsv")
C_PR, C_ME = PAL["blue"], PAL["magenta"]
fig = new_figure(height_mm=64)

# ------------------------------------------------------------------ A: records x reagents
axA = mm_axes(fig, 47, 11, 34, 42)
style_axes(axA)
records = [("Wang 2026", 2026, "Nat Commun", "definite", {"10569_28", "6373_54", "9275_2"})]
LEG = {"SCGB1A1": "10569_28", "SEMG2": "6373_54", "CTSL": "9275_2", "CC16": "10569_28"}
for p in papers:
    names = {LEG[n] for n in p["legacy_names"].split("|") if n}
    if p["class"] == "current name":
        names = {"6373_54"}
    records.append((p["paper"], int(p["year"]), p["journal"], p["class"], names))
gw = {d["reagent"] for d in docs if d["paper"] == "GWAS Catalog" and d["name_printed"]}
records.append(("GWAS Catalog", 2022, "AGES study records", "definite", gw))
JABB = {"Gynecologic Oncology": "Gynecol Oncol", "Nature Communications": "Nat Commun", "NPJ Parkinson's Disease": "NPJ Parkinsons Dis",
        "Respiratory Research": "Respir Res", "Journal of Prevention of Alzheimer's Disease": "J Prev Alzheimers Dis",
        "Journal of Cachexia, Sarcopenia and Muscle": "J Cachexia Sarcopenia Muscle", "Frontiers in Neurology": "Front Neurol"}
records.sort(key=lambda r: (r[1], r[0]))
for i, (key, year, journal, cls, names) in enumerate(records):
    y = i
    for j, (sid, printed, measured) in enumerate(CONFLICT):
        if sid not in names:
            continue
        if cls == "current name":
            axA.scatter([j], [y], s=26, marker="o", color=PAL["mid"], lw=0)
        elif cls == "definite":
            axA.scatter([j], [y], s=26, marker="o", color=C_PR, lw=0)
        else:
            axA.scatter([j], [y], s=24, marker="o", facecolor="white", edgecolor=C_PR, lw=0.9)
    label = f"{key}, {JABB.get(journal, journal)}" if key != "GWAS Catalog" else "GWAS Catalog (AGES records)"
    axA.text(-0.6, y, label, ha="right", va="center", fontsize=6)
axA.set_ylim(len(records) - 0.4, -0.6)
axA.set_xlim(-0.5, 2.5)
axA.set_xticks(range(3))
axA.set_xticklabels([f"{gene(p)}\n({sid.replace('_', '-')})" for sid, p, _ in CONFLICT], fontsize=6)
axA.xaxis.tick_top()
axA.spines["bottom"].set_visible(False)
axA.spines["top"].set_visible(False)
axA.spines["left"].set_visible(False)
axA.set_yticks([])
axA.tick_params(axis="x", length=0)
axA.scatter([], [], s=20, color=C_PR, lw=0, label="Legacy name, reagent ID or instrument shown")
axA.scatter([], [], s=18, facecolor="white", edgecolor=C_PR, lw=0.9, label="Legacy name, data source only")
axA.scatter([], [], s=20, color=PAL["mid"], lw=0, label="Current name")
axA.legend(loc="upper left", bbox_to_anchor=(-1.32, 0.0), ncol=3, fontsize=5.5, columnspacing=0.8)
panel_letter(fig, axA, "A", dx_mm=-44, dy_mm=4)

# ------------------------------------------------------------------ B: same protein under two names, paired estimates
axB = mm_axes(fig, 98, 15, 34, 38)
style_axes(axB)
lim = (-0.55, 0.25)
axB.plot(lim, lim, color=PAL["ink2"], lw=0.5, ls="--", zorder=0)
axB.axhline(0, color=PAL["light"], lw=0.5, zorder=0)
axB.axvline(0, color=PAL["light"], lw=0.5, zorder=0)
style = {("Wang 2026", "MFAP2"): ("o", C_ME, True, f"Wang 2026, {gene('MFAP2')} pairs"),
         ("Wang 2026", "DLK1"): ("D", PAL["violet"], True, f"Wang 2026, {gene('DLK1')} pair"),
         ("Considine 2021", "DLK1"): ("s", PAL["violet"], True, "Considine 2021"),
         ("Wei 2025", "DLK1"): ("^", PAL["violet"], False, "Wei 2025")}
seen = set()
for p in pairs:
    mk, col, filled, lab = style[(p["paper"], p["measured_gene"])]
    kw = dict(color=col, lw=0) if filled else dict(facecolor="white", edgecolor=col, lw=0.9)
    axB.scatter([float(p["measured_estimate"])], [float(p["legacy_estimate"])], s=18, marker=mk, zorder=3,
                label=lab if lab not in seen else None, **kw)
    seen.add(lab)
axB.set_xlim(*lim)
axB.set_ylim(*lim)
axB.set_xlabel("Estimate, reagent named\nfor the annotated protein")
axB.set_ylabel("Estimate, reagent with legacy name")
axB.legend(loc="upper left", fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
panel_letter(fig, axB, "B", dx_mm=-12, dy_mm=2)

# ------------------------------------------------------------------ C: development status, printed vs measured protein
axC = mm_axes(fig, 148, 15, 21, 38)
style_axes(axC)
hits = num["trial_searches_hits"]
bars = [("SEMG2", max(hits["SEMG2"], hits["semenogelin"]), C_PR), ("DLK1", num["dlk1_phase1_agents"], C_ME),
        ("SCGB1A1", num["rhcc10_completed_trials"], C_PR),
        ("MFAP2", max(hits["MFAP2"], hits["microfibrillar-associated protein 2"]), C_ME)]
ys = [3.2, 2.4, 1.0, 0.2]
for (g, v, col), y in zip(bars, ys):
    axC.barh(y, v, height=0.6, color=col, lw=0)
    if v == 0:
        axC.text(0.06, y, "none found", va="center", ha="left", fontsize=5.5)
axC.set_yticks(ys)
axC.set_yticklabels([gene(g) for g, _, _ in bars])
axC.set_xlim(0, 2.4)
axC.set_xticks([0, 1, 2])
axC.set_xlabel("Registered trials of an\nagent directed at it")
axC.tick_params(axis="y", length=0)
axC.text(0.08, 2.4, f"phase {num['dlk1_trial_phases']}", ha="left", va="center", fontsize=5.5)
axC.text(0.08, 1.0, f"phase {num['rhcc10_trial_phases']}", ha="left", va="center", fontsize=5.5)
axC.set_ylim(-0.3, 3.6)
panel_letter(fig, axC, "C", dx_mm=-14, dy_mm=2)

audit_text(fig)
FIG.mkdir(parents=True, exist_ok=True)
save(fig, str(FIG / "fig2"))
SITE.mkdir(parents=True, exist_ok=True)
shutil.copyfile(FIG / "fig2.png", SITE / "fig2.png")
print("wrote", FIG / "fig2")
