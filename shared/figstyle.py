"""House figure style for Biomedical Bets figures (mirrors the lab's paper figures).

Rules (from the lab's figure reviews):
  - Arial (Liberation Sans fallback), 7 pt text, 6 pt ticks; all text in ink #231f20, regular weight.
  - Bold only for panel letters (capitals: A, B, C ...).
  - Sentence case everywhere (titles, axis labels, legends). Minimal in-figure text: statistics and notes go in the caption.
  - Colour goes on marks only, never on text. Cool Proto pastels; no dark teal.
  - Full letter text width is 171.9 mm (6.77 in). Lay panels out horizontally; even, comfortable gutters; no dead space.

Usage:
    import sys; from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))   # from analysis/<slug>/
    from figstyle import *
    fig = new_figure(height_mm=80)
    ax = fig.add_axes([...]); style_axes(ax); panel_letter(fig, ax, "A")
    save(fig, "/path/fig1")            # writes fig1.pdf and fig1.png (300 dpi)
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

INK = "#231f20"
PAL = {
    # neutrals
    "ink": INK, "ink2": "#6d6e71", "mid": "#b6b8ba", "mid2": "#cbcdce", "light": "#e2e3e4", "faint": "#f2f2f2",
    # Proto cool pastels (marks) and their deeper versions (for small marks / lines)
    "blue": "#5f8fe0", "blue_light": "#b5d1ff", "blue_dark": "#1e4c80",
    "violet": "#6a55a5", "violet_light": "#dfdaf5", "violet_mid": "#b3a9d9",
    "magenta": "#be6598", "magenta_light": "#efd3e4",
    "sage": "#86b47a", "sage_light": "#c4e2b4",
    "dusty": "#71a0b6", "dusty_dark": "#4283a0",
    "lavender": "#b6aeee", "mauve": "#b16f89",
    "wheat": "#e0c8ae", "peach": "#e0b593", "taupe": "#dfcfb4",
    "red": "#ad4c3f",
}
SEQ_BLUE = ["#dfe6f5", "#b5d1ff", "#7badff", "#5f8fe0", "#4174dd", "#3b5e94", "#1e4c80"]
FULL_W_MM = 171.9
MM = 1 / 25.4


def _font():
    names = {f.name for f in fm.fontManager.ttflist}
    for n in ("Arial", "Liberation Sans"):
        if n in names:
            return n
    raise RuntimeError("Neither Arial nor Liberation Sans is available to matplotlib")


FONT = _font()
plt.rcParams.update({
    "font.family": FONT, "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "legend.fontsize": 6, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.edgecolor": INK, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "axes.labelpad": 2.0, "lines.linewidth": 0.8, "patch.linewidth": 0.5, "legend.frameon": False,
    "legend.handlelength": 1.0, "legend.handletextpad": 0.4, "legend.borderaxespad": 0.2, "legend.labelspacing": 0.3,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 300, "figure.dpi": 150,
    "axes.spines.top": False, "axes.spines.right": False, "mathtext.default": "regular",
    # $\it{GENE}$ labels use the same face as the rest of the figure (default mathtext italics fall back to DejaVu)
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": f"{FONT}:italic", "mathtext.bf": f"{FONT}:bold",
    # mathtext keeps digits upright inside \it, so gene() routes through the otherwise unused \mathcal slot instead
    "mathtext.cal": f"{FONT}:italic",
})


def gene(symbol):
    """Italic gene symbol for use inside a mixed label, digits included: f"{gene('TREM2')} share (%)"."""
    return r"$\mathcal{" + symbol + "}$"


def new_figure(height_mm, width_mm=FULL_W_MM):
    return plt.figure(figsize=(width_mm * MM, height_mm * MM))


def style_axes(ax, grid=False):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if grid:
        ax.grid(axis="y", color=PAL["light"], lw=0.4, zorder=0)
        ax.set_axisbelow(True)
    return ax


def panel_letter(fig, ax, letter, dx_mm=-6.0, dy_mm=1.5):
    """Bold capital panel letter at the top-left of ax (offsets in mm relative to the axes' top-left corner)."""
    bb = ax.get_position()
    W, H = fig.get_size_inches() / MM
    fig.text(bb.x0 + dx_mm / W, bb.y1 + dy_mm / H, letter, fontsize=9, fontweight="bold", color=INK, ha="left", va="bottom")


def mm_axes(fig, x_mm, y_mm, w_mm, h_mm, **kw):
    """Axes placed in millimetres from the figure's bottom-left corner."""
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([x_mm / W, y_mm / H, w_mm / W, h_mm / H], **kw)


def save(fig, path_noext, png=True, svg=False):
    os.makedirs(os.path.dirname(path_noext) or ".", exist_ok=True)
    # Fixed metadata so that re-running a figure script reproduces the files exactly.
    fig.savefig(path_noext + ".pdf", metadata={"CreationDate": None, "ModDate": None})
    if png:
        fig.savefig(path_noext + ".png", dpi=300, metadata={"Software": None})
    if svg:
        fig.savefig(path_noext + ".svg")
    plt.close(fig)


def audit_text(fig):
    """Fail if any text is coloured or bold (except single-capital panel letters)."""
    import matplotlib.colors as mc
    bad = []
    for t in fig.findobj(matplotlib.text.Text):
        s = t.get_text()
        if not s.strip():
            continue
        if mc.to_hex(t.get_color()) != INK:
            bad.append(f"colour {mc.to_hex(t.get_color())}: {s!r}")
        if t.get_fontweight() in ("bold", 700) and not (len(s) == 1 and s.isupper()):
            bad.append(f"bold: {s!r}")
    if bad:
        raise ValueError("figure style violations:\n  " + "\n  ".join(bad))
