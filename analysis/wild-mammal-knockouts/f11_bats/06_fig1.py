"""Figure 1: F11 loss across bat families (TOGA calls, shared lesions, KLKB1 control), F11 in 16 other assemblies,
and the minimum number of independent losses."""
import csv
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "shared"))
from figstyle import PAL, INK, new_figure, mm_axes, panel_letter, save, audit_text, gene  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

RES = HERE / "results"
N = json.load(open(HERE / "numbers.json"))
LOST, KEPT, GRAY = PAL["magenta"], PAL["blue_light"], PAL["light"]


def ital(s):
    return gene(s.replace(" ", r"\ "))


def pill(ax, x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.18",
                                fc=fc, ec="none", lw=0))
    ax.text(x, y, text, ha="center", va="center", fontsize=6)


fig = new_figure(height_mm=138)

# ---------------- A: family tree with TOGA calls ----------------
TIPS = [("Pteropodidae", "Fruit bats", "Pteropodidae"),
        ("Rhinopomatidae", "Mouse-tailed bats", "Rhinopomatidae"),
        ("Craseonycteridae", "Bumblebee bat", "Craseonycteridae"),
        ("Megadermatidae", "False vampire bats", "Megadermatidae"),
        ("Rhinolophidae", "Horseshoe bats", "Rhinolophidae"),
        ("Hipposideridae", "Roundleaf bats", "Hipposideridae"),
        ("Noctilionidae", "Bulldog bat", "Noctilionidae"),
        ("Mormoops", "Ghost-faced bat", "Mormoopidae"),
        ("Pteronotus", "Mustached bat", "Mormoopidae"),
        ("Phyllostomidae", "Leaf-nosed bats", "Phyllostomidae"),
        ("Emballonuridae", "Sheath-tailed bats", "Emballonuridae"),
        ("Molossidae", "Free-tailed bats", "Molossidae"),
        ("Miniopteridae", "Bent-winged bats", "Miniopteridae"),
        ("Vespertilionidae", "Vesper bats", "Vespertilionidae")]
TREE = ("((Pteropodidae,((Rhinopomatidae,Craseonycteridae),(Megadermatidae,(Rhinolophidae,Hipposideridae)))),"
        "((Noctilionidae,((Mormoops,Pteronotus),Phyllostomidae)),(Emballonuridae,(Molossidae,"
        "(Miniopteridae,Vespertilionidae)))))")
calls = list(csv.DictReader(open(RES / "toga_calls.tsv"), delimiter="\t"))


def tip_rows(key):
    if key in ("Mormoops", "Pteronotus"):
        return [r for r in calls if r["genus"] == key]
    return [r for r in calls if r["family"] == key]


def parse(s):
    if s[0] != "(":
        return s
    depth, parts, cur = 0, [], ""
    for ch in s[1:-1]:
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
            continue
        depth += ch == "("
        depth -= ch == ")"
        cur += ch
    parts.append(cur)
    return [parse(p) for p in parts]


tree = parse(TREE)
order = [t[0] for t in TIPS]
nrow = len(TIPS)
row_h = 4.3
top_y = 128.0
y_of = {t: top_y - row_h * i for i, t in enumerate(order)}

axA = mm_axes(fig, 0, 66, 171.9, 70)
axA.set_xlim(0, 171.9)
axA.set_ylim(66, 136)
axA.axis("off")
x_tip = 30.0


def depth(node):
    return 0 if isinstance(node, str) else 1 + max(depth(c) for c in node)


D = depth(tree)
step = (x_tip - 3.0) / D


def draw(node, level):
    """rectangular cladogram; returns the y of the node; leaves aligned at x_tip"""
    if isinstance(node, str):
        return y_of[node]
    x = 3.0 + level * step
    ys = []
    for c in node:
        yc = draw(c, level + 1)
        xc = x_tip if isinstance(c, str) else 3.0 + (level + 1) * step
        axA.plot([x, xc], [yc, yc], color=INK, lw=0.6, solid_capstyle="butt")
        ys.append(yc)
    axA.plot([x, x], [min(ys), max(ys)], color=INK, lw=0.6)
    return (min(ys) + max(ys)) / 2


yr = draw(tree, 0)
axA.plot([1.5, 3.0], [yr, yr], color=INK, lw=0.6)

clade = {c: v for c, v in N["clades"].items()}
shared = {"Pteropodidae": ("Pteropodidae", None), "Rhinolophidae": ("Rhinolophidae+Hipposideridae", "Rhinolophidae"),
          "Hipposideridae": ("Rhinolophidae+Hipposideridae", "Hipposideridae"),
          "Vespertilionidae": ("Vespertilionidae", None), "Molossidae": ("Molossidae", None)}
def lesion_label(c):
    """Panel A label for a clade's shared mutation, built from numbers.json (clades.<clade>.mut, change, codon)."""
    if c["mut"] in ("FS_DEL", "FS_INS"):
        kind = "deletion" if c["mut"] == "FS_DEL" else "insertion"
        return f"{abs(int(c['change']))}-nt {kind}, codon {c['codon']}"
    if c["mut"] == "STOP":
        return f"Stop {c['change'].replace('->', '>')}, codon {c['codon']}"
    raise SystemExit(f"no label rule for mutation type {c['mut']}")


lesion_txt = {cname: lesion_label(c) for cname, c in clade.items()}
les = {r["family"]: r for r in csv.DictReader(open(RES / "f11_lesions.tsv"), delimiter="\t")}
fam_of_dir = {r["dir"]: r["family"] for r in calls}
lesrows = list(csv.DictReader(open(RES / "f11_lesions.tsv"), delimiter="\t"))

xc = [88.0, 104.0, 162.0]
hdr_y = top_y + 5.2
axA.text(xc[0], hdr_y, gene("F11") + " lost\n(TOGA call L)", ha="center", va="center", fontsize=6.5)
axA.text(xc[1] - 6.5, hdr_y, "Most widely shared mutation", ha="left", va="center", fontsize=6.5)
axA.text(xc[2], hdr_y, gene("KLKB1") + " kept\n(call I or PI)", ha="center", va="center", fontsize=6.5)
for key, common, famname in TIPS:
    y = y_of[key]
    rows = tip_rows(key)
    n = len(rows)
    label = f"{common} ({famname})" if key not in ("Mormoops", "Pteronotus") else f"{common} ({ital(key)})"
    axA.text(x_tip + 1.5, y, label, ha="left", va="center", fontsize=6.5)
    if n == 0:
        pill(axA, xc[0], y, 13, 3.3, "not in TOGA", GRAY)
        pill(axA, xc[2], y, 13, 3.3, "", "none")
        continue
    nl = sum(r["F11"] == "L" for r in rows)
    pill(axA, xc[0], y, 13, 3.3, f"{nl}/{n}", LOST if nl == n else (PAL["magenta_light"] if nl > 0 else GRAY))
    nk = sum(r["KLKB1"] in ("I", "PI") for r in rows)
    pill(axA, xc[2], y, 13, 3.3, f"{nk}/{n}", KEPT if nk == n else GRAY)
    if key in shared:
        cname, sub = shared[key]
        c = clade[cname]
        dirs = {r["dir"] for r in lesrows if int(r["codon"]) == c["codon"] and r["mut"] == c["mut"]
                and r["change"] == c["change"] and r["masked"] == "unmasked"}
        k = sum(r["dir"] in dirs for r in rows)
        pill(axA, xc[1], y, 13, 3.3, f"{k}/{n}", LOST if k == n else PAL["magenta_light"])
        axA.text(xc[1] + 7.8, y, lesion_txt[cname], ha="left", va="center", fontsize=6)
    else:
        axA.text(xc[1], y, "–", ha="center", va="center", fontsize=6)
axA.plot([x_tip + 1, 171.9], [top_y + 2.4, top_y + 2.4], color=PAL["mid"], lw=0.4)
axA.text(x_tip + 1.5, hdr_y, "Family (64 TOGA assemblies)", ha="left", va="center", fontsize=6.5)
fig.text(0.0, 136 / 138, "A", fontsize=9, fontweight="bold", color=INK, ha="left", va="top")

# ---------------- B: F11 at the KLKB1 locus in 16 other assemblies ----------------
loc = list(csv.DictReader(open(RES / "f11_locus.tsv"), delimiter="\t"))
axB = mm_axes(fig, 44, 9, 46, 54)
y = 0
yt, ylab = [], []
for grp in ["loss_independent", "control"]:
    rows = [r for r in loc if r["group"] == grp]
    for r in rows:
        cov = float(r["F11_phydis_cov"]) if r["F11_phydis_cov"] else 0.0
        col = {"intact": PAL["blue"], "remnant": LOST, "not found": GRAY}[r["call"]]
        if r["call"] == "not found":
            axB.plot([2.5], [y], marker="x", ms=3.5, mew=0.8, color=PAL["ink2"], clip_on=False)
            note = "not found" + (", gap nearby" if int(r["n_near"]) > 0 else "")
        else:
            axB.barh(y, cov * 100, height=0.62, color=col, edgecolor="none")
            fs, st = int(r["F11_phydis_fs"]), int(r["F11_phydis_st"])
            note = "intact" if (fs == 0 and st == 0) else f"{fs} FS, {st} stop" + ("s" if st != 1 else "")
            if r["label"] == "Trachops_cirrhosus":
                note = "intact (bat query)"
        axB.text(104, y, note, ha="left", va="center", fontsize=6)
        yt.append(y)
        ylab.append(ital(" ".join(r["label"].split("_")[:2])) + (" (Raegyp2.0)" if "Raegyp2" in r["label"] else ""))
        y -= 1
    y -= 1.6
axB.set_yticks(yt)
axB.set_yticklabels(ylab, fontsize=6)
axB.set_ylim(y + 0.5, 0.7)
axB.set_xlim(0, 100)
axB.set_xticks([0, 50, 100])
axB.set_xlabel("Leaf-nosed bat FXI aligned beside " + gene("KLKB1") + " (%)")
axB.spines["left"].set_visible(False)
axB.tick_params(axis="y", length=0)
for s in ["top", "right"]:
    axB.spines[s].set_visible(False)
nloss = N["independent"]["n"]
axB.text(-82, 0.9, "Families with " + gene("F11") + " lost", ha="left", va="bottom", fontsize=6.5)
axB.text(-82, -nloss - 0.75, "Leaf-nosed bats", ha="left", va="bottom", fontsize=6.5)
panel_letter(fig, axB, "B", dx_mm=-42, dy_mm=4)

# ---------------- C: minimum number of independent losses ----------------
ev = list(csv.DictReader(open(RES / "min_events.tsv"), delimiter="\t"))
ev.sort(key=lambda r: -int(r["min_events"]))
axC = mm_axes(fig, 152, 9, 18, 54)
cols = [("single_assembly_losses", "True", "Single-\nassembly\nlosses"), ("emballonuridae", "True", "Sheath-\ntailed\nbats"),
        ("miniopterus_natalensis", "intact", "M. natalensis\nintact")]
axM = mm_axes(fig, 124, 9, 27, 54)
axM.set_xlim(-0.5, 2.5)
axM.set_ylim(len(ev) - 0.5, -0.5)
axM.axis("off")
for i, r in enumerate(ev):
    for j, (k, v, _) in enumerate(cols):
        on = r[k] == v
        axM.plot([j], [i], marker="o", ms=4.2, mfc=PAL["violet"] if on else "white", mec=PAL["violet"] if on else PAL["mid"],
                 mew=0.6)
HDR = ["Single-\nassembly\nlosses", "Sheath-\ntailed\nbats", ital("Miniopterus") + "\n" + ital("natalensis") + "\nintact"]
for j, lab in enumerate(HDR):
    axM.text(j, -0.8, lab, ha="center", va="bottom", fontsize=5.6, linespacing=1.05)
axC.barh(range(len(ev)), [int(r["min_events"]) for r in ev], height=0.62, color=PAL["violet_mid"], edgecolor="none")
for i, r in enumerate(ev):
    axC.text(int(r["min_events"]) + 0.3, i, r["min_events"], ha="left", va="center", fontsize=6)
axC.set_ylim(len(ev) - 0.5, -0.5)
axC.set_xlim(0, 9.5)
axC.set_yticks([])
axC.set_xticks([0, 4, 8])
axC.spines["left"].set_visible(False)
axC.set_xlabel("Minimum losses")
panel_letter(fig, axM, "C", dx_mm=-4, dy_mm=4)

audit_text(fig)
out = HERE / "figures" / "fig1"
save(fig, str(out))
print("wrote", out)
