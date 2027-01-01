"""Place each GEO record's matrix against the descriptor's sample key (Table 2) and donor table (Table 1).

For each record: the donor and diabetes status the descriptor assigns to its title, the donor that the attached
file's dbGaP name belongs to, the record that the file's slide and capture area point to, the sex read from XIST and
Y-chromosome genes, and which mask (and image) the matrix fits best.
"""
import numpy as np
import pandas as pd

from common import descriptor, write
from common import RES

F = pd.read_csv(RES / "files.tsv", sep="\t")
T = descriptor()
by_geo, by_dbgap = T.set_index("geo"), T.set_index("dbgap")
fit = {k: pd.read_csv(RES / f"fit_{k}.tsv", sep="\t", index_col=0) for k in ("depth", "genes", "image")}
title_of = F.set_index("gsm").title
gsm_of = F.set_index("title").gsm


def area_title(slide, area):
    # capture areas A1-D1 on slides Vis2 and Vis3 are titled by their letter; Vis5 areas (1A ... 4B) keep their name
    return f"{slide}-{area[0] if len(area) == 2 and area[1] == '1' else area}"


rows = []
for _, r in F.iterrows():
    rec = by_geo.loc[r.title]
    fil = by_dbgap.loc[r.file_dbgap]
    slide = r.file_dbgap.split("_")[0]
    implied = area_title(slide, r.file_area)
    dup = (F.content_sha256 == r.content_sha256).sum() > 1
    sex = "F" if r.xist_cpm > 10 * max(r.y_cpm, 1) else ("M" if r.y_cpm > 10 * max(r.xist_cpm, 1) else "?")
    d = fit["depth"].loc[r.gsm]
    best = d.idxmax()
    if r.file_dbgap == rec.dbgap:
        kind = "own file"
    elif fil.donor == rec.donor:
        kind = "same donor, other section"
    else:
        kind = "other donor"
    rows.append(dict(gsm=r.gsm, title=r.title, label=r.label, record_donor=int(rec.donor), record_status=rec.status,
                     record_sex=rec.sex, file_dbgap=r.file_dbgap, file_area=r.file_area, file_donor=int(fil.donor),
                     file_status=fil.status, file_sex=fil.sex, implied_title=implied,
                     implied_matches_key=implied == fil.geo, kind=kind, duplicate_content=dup, expr_sex=sex,
                     xist_cpm=r.xist_cpm, y_cpm=r.y_cpm, own_auc=d[r.gsm], best_mask=title_of[best], best_auc=d.max(),
                     implied_auc=d[gsm_of[implied]], own_is_best=best == r.gsm, implied_is_best=best == gsm_of[implied],
                     best_mask_donor=int(by_geo.loc[title_of[best], "donor"]),
                     genes_best=title_of[fit["genes"].loc[r.gsm].idxmax()],
                     image_own_auc=fit["image"].loc[r.gsm, r.gsm], image_own_is_best=fit["image"].loc[r.gsm].idxmax() == r.gsm))
M = pd.DataFrame(rows)
assert M.implied_matches_key.all(), "capture area and descriptor key disagree"
write(M, "mapping.tsv")
cols = ["title", "label", "record_donor", "file_dbgap", "file_area", "file_donor", "file_status", "kind",
        "duplicate_content", "expr_sex", "own_auc", "implied_title", "implied_auc", "best_mask", "best_auc"]
print(M[cols].round(3).to_string(index=False))
first, later = M.iloc[:8], M.iloc[8:]
print("first eight: own mask best", int(first.own_is_best.sum()), "| file-named record's mask best", int(first.implied_is_best.sum()),
      "| best mask from the file donor's block", int((first.best_mask_donor == first.file_donor).sum()))
print("later eight: own mask best", int(later.own_is_best.sum()), "own AUC", later.own_auc.min().round(3), later.own_auc.max().round(3))
print("expression sex agrees with the file's donor:", int((M.expr_sex == M.file_sex).sum()), "of", len(M),
      "| with the record's donor:", int((M.expr_sex == M.record_sex).sum()))
print("detected-genes criterion picks the same best mask:", int((M.genes_best == M.best_mask).sum()), "of", len(M))
print("image fits its own mask best:", int(M.image_own_is_best.sum()), "min AUC", M.image_own_auc.min().round(3))
