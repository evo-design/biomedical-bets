"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import numpy as np
import pandas as pd

from common import A, RES, descriptor

r = lambda f, **kw: pd.read_csv(RES / f, sep="\t", **kw)
F, M = r("files.tsv"), r("mapping.tsv")
fit = {k: r(f"fit_{k}.tsv", index_col=0) for k in ("depth", "genes", "image")}
gsm_of = M.set_index("title").gsm
a3 = lambda v: round(float(v), 3)
N = {}

T = descriptor()
don = T.drop_duplicates("donor")
N["deposit"] = dict(records=len(F), donors=len(don), donors_t2d=int((don.status == "T2D").sum()),
                    donors_ngt=int((don.status == "NGT").sum()), first_batch=8,
                    distinct_file_sha256=int(F.file_sha256.nunique()),
                    distinct_contents=int(F.content_sha256.nunique()), distinct_masks=int(F.mask_sha256.nunique()),
                    barcodes=int(F.barcodes.iloc[0]))
assert (F.barcodes == N["deposit"]["barcodes"]).all()

# duplicate pair
d = F[F.content_sha256.duplicated(keep=False)]
assert d.label.nunique() == 1 and len(d) == 2 and d.file_bytes.nunique() == 1 and d.total_umi.nunique() == 1 and d.file_sha256.nunique() == 2
sp = r("spot_pairs.tsv")
dup, seq = sp[sp.pair == "duplicate"], sp[sp.pair == "sequential"]
N["duplicate"] = dict(titles=d.title.tolist(), label=str(d.label.unique()[0]), bytes=int(d.file_bytes.iloc[0]),
                      umi=int(d.total_umi.iloc[0]), spots=len(dup), spots_identical=int((dup.depth_a == dup.depth_b).sum()),
                      seq_spots=len(seq), seq_spots_identical=int((seq.depth_a == seq.depth_b).sum()),
                      auc_c_mask=a3(fit["depth"].loc[gsm_of["Vis3-C"], gsm_of["Vis3-C"]]),
                      auc_d_mask=a3(fit["depth"].loc[gsm_of["Vis3-C"], gsm_of["Vis3-D"]]))

# mask fits
first, later = M.iloc[:8], M.iloc[8:]
cross = M[M.kind == "other donor"]
same = M[M.kind == "same donor, other section"]
dep = fit["depth"]
N["fit"] = dict(first_own_best=int(first.own_is_best.sum()), first_implied_best=int(first.implied_is_best.sum()),
                first_block_best=int((first.best_mask_donor == first.file_donor).sum()),
                later_own_best=int(later.own_is_best.sum()),
                later_own_min=a3(later.own_auc.min()), later_own_max=a3(later.own_auc.max()),
                genes_same_best=int((M.genes_best == M.best_mask).sum()),
                genes_later_own_best=int(sum(fit["genes"].loc[g].idxmax() == g for g in later.gsm)),
                image_own_best=int(M.image_own_is_best.sum()),
                image_own_min=a3(min(fit["image"].loc[g, g] for g in M.gsm)),
                image_own_max=a3(max(fit["image"].loc[g, g] for g in M.gsm)))
N["fit"]["records"] = {row.title: dict(own=a3(dep.loc[row.gsm, row.gsm]), implied=a3(dep.loc[row.gsm, gsm_of[row.implied_title]]),
                                       best=a3(dep.loc[row.gsm].max()), best_mask=row.best_mask, kind=row.kind)
                       for row in first.itertuples()}
N["fit"]["cross_own_min"] = a3(min(dep.loc[g, g] for g in cross.gsm))
N["fit"]["cross_own_max"] = a3(max(dep.loc[g, g] for g in cross.gsm))
N["fit"]["cross_implied_min"] = a3(min(dep.loc[g, gsm_of[t]] for g, t in zip(cross.gsm, cross.implied_title)))
N["fit"]["cross_implied_max"] = a3(max(dep.loc[g, gsm_of[t]] for g, t in zip(cross.gsm, cross.implied_title)))

# what the GEO labels do
N["labels"] = dict(cross_donor=len(cross), cross_labelled_t2d=int((cross.label == "T2D").sum()),
                   cross_labelled_ngt=int((cross.label == "NGT").sum()), same_donor_other_section=len(same),
                   label_wrong=int((M.label != M.file_status).sum()),
                   sections_absent=int(len(T) - F.content_sha256.nunique()), implied_matches_key=int(M.implied_matches_key.sum()))

# sex from expression
fem, mal = M[M.expr_sex == "F"], M[M.expr_sex == "M"]
assert len(fem) + len(mal) == len(M)
N["sex"] = dict(female=len(fem), male=len(mal), agree_file=int((M.expr_sex == M.file_sex).sum()),
                agree_record=int((M.expr_sex == M.record_sex).sum()),
                female_xist_min=round(fem.xist_cpm.min(), 1), female_xist_max=round(fem.xist_cpm.max(), 1),
                female_y_min=round(fem.y_cpm.min(), 1), female_y_max=round(fem.y_cpm.max(), 1),
                male_xist_min=round(mal.xist_cpm.min(), 2), male_xist_max=round(mal.xist_cpm.max(), 1),
                male_xist_max_2dp=round(mal.xist_cpm.max(), 2),
                male_y_min=round(mal.y_cpm.min(), 1),
                male_y_max=round(mal.y_cpm.max(), 1), y_genes=7)

# dates and file order
dt = r("dates.tsv")
for k in ("raw_feature_bc_matrix.h5", "tissue_positions", "scalefactors", "tissue_lowres_image"):
    assert dt[dt.kind == k].date.nunique() == 1, k
assert dt[dt.kind.isin([".jpg", ".tif"])].date.nunique() == 1
day = lambda k: str(dt[dt.kind == k].date.unique()[0])
N["dates"] = dict(matrices=day("raw_feature_bc_matrix.h5"), histology=str(dt[dt.kind.isin([".jpg", ".tif"])].date.unique()[0]),
                  positions=day("tissue_positions"), scalefactors=day("scalefactors"), lowres=day("tissue_lowres_image"),
                  series_status=day("series status"), series_last_update=day("series last_update_date"),
                  accessed=day("accessed"))
# day of the month of each date, as written on the page ("April 17, 2024")
N["dates"]["days"] = {k: int(pd.to_datetime(v.replace("Public on ", "")).day) for k, v in N["dates"].items()}
fo = r("file_order.tsv").set_index("check").value
N["order"] = dict(files_sorted=fo["matrix file names in accession order are sorted"] in (True, "True"),
                  titles_sorted=fo["record titles in accession order are sorted"] in (True, "True"),
                  image_matrix_same_name=int(fo["records whose 2024 image and matrix share a dbGaP name"]))
z = r("zenodo_files.tsv").set_index("file").bytes
N["zenodo"] = dict(files=len(z), distinct_sizes=int(z.nunique()), vis3_s3=int(z["Vis3_S3.cloupe"]),
                   vis3_s4=int(z["Vis3_S4.cloupe"]))
(A / "numbers.json").write_text(json.dumps(N, indent=1) + "\n")
print(json.dumps(N, indent=1))
