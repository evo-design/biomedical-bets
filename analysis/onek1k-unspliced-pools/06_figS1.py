"""Supplementary figure S1 (analysis only): a barcode row joined to the CELLxGENE cell with the same barcode in its own
pool holds the molecules CELLxGENE counted for that cell; the cell with the same barcode in another pool does not."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import figstyle as fs  # noqa: E402

h = pd.read_csv(HERE / "results" / "onek1k_join_check.tsv", sep="\t")
P = fs.PAL
fig = fs.new_figure(50, 90)
ax = fs.mm_axes(fig, 14, 10, 70, 36)
x = h.bin_left.values + 0.05
for col, c, lab in [("other_pool", P["mid"], "Same barcode, another pool"), ("same_pool", P["blue"], "Same barcode, same pool")]:
    ax.plot(x, h[col] / h[col].sum() * 100, color=c, lw=1.0, label=lab)
ax.set_xlabel("Recounted / published counts per cell (log2)")
ax.set_ylabel("Rows (%)")
ax.set_xlim(-6, 6)
ax.legend(loc="upper left")
fs.style_axes(ax)
fs.audit_text(fig)
fs.save(fig, str(HERE / "figures" / "figS1"))
print("wrote figS1")
