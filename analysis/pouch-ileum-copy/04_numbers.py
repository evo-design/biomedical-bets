"""Step 04: collect every number shown on the page into numbers.json (light; reads results/ only)."""
import json

import numpy as np
import pandas as pd

from common import COPY_BLOCK, HERE, ILEUM_FILE, POUCH_FILE, RES, SOURCE_BLOCK, file_key

ident = json.load(open(RES / "identity.json"))
comp = json.load(open(RES / "composition_summary.json"))
geo = json.load(open(RES / "geo_record.json"))
inputs = pd.read_csv(RES / "input_sha256.tsv", sep="\t").set_index("file")
ov = pd.read_csv(RES / "barcode_overlaps.tsv", sep="\t")
rr = pd.read_csv(RES / "block_vs_file_r.tsv", sep="\t")
rf = pd.read_csv(RES / "rna_files.tsv", sep="\t").set_index("rna_file")
rp = pd.read_csv(RES / "rna_pairs.tsv", sep="\t")
vp = pd.read_csv(RES / "vdj_pairs.tsv", sep="\t")
vr = pd.read_csv(RES / "vdj_to_rna.tsv", sep="\t")
sha = pd.read_csv(RES / "raw_member_sha256.tsv", sep="\t")
bp = pd.read_csv(RES / "block_pairs.tsv", sep="\t")
cd = pd.read_csv(RES / "content_dups.tsv", sep="\t")

N = {}
# merged release
N["merged"] = {
    "cells": ident["cells"], "genes": ident["genes"], "nonzeros": ident["nonzeros"], "blocks": len(ident["blocks"]),
    "copy_block_cells": ident["blocks"][COPY_BLOCK]["cells"],
    "copy_block_first_column": ident["blocks"][COPY_BLOCK]["first_column"],
    "source_block_first_column": ident["blocks"][SOURCE_BLOCK]["first_column"],
    "sha256_equal": ident["sha256_copy_block"] == ident["sha256_source_block"],
    "sha256_prefix": ident["sha256_copy_block"][:8],
    "fields_per_block": ident["fields_per_block"],
    "differing_fields": ident["differing_fields"],
    "nonzeros_each": ident["nonzeros_copy_block"],
    "max_abs_expm1_minus_round": round(ident["max_abs_expm1_minus_round"], 3),
    "cells_sharing_content": ident["cells_with_shared_content_hash"],
    "content_hash_groups": ident["content_hash_groups"],
    "content_dup_block_pairs": cd["blocks"].tolist(),
    "block_pairs": int(len(bp)),
}
other = bp[~((bp.block_a == COPY_BLOCK) & (bp.block_b == SOURCE_BLOCK)) & ~((bp.block_a == SOURCE_BLOCK) & (bp.block_b == COPY_BLOCK))]
pair = bp[((bp.block_a == COPY_BLOCK) & (bp.block_b == SOURCE_BLOCK)) | ((bp.block_a == SOURCE_BLOCK) & (bp.block_b == COPY_BLOCK))].iloc[0]
N["merged"]["pair_shared_barcodes"] = int(pair.shared_barcodes)
N["merged"]["other_pairs"] = int(len(other))
N["merged"]["other_pairs_max_shared_barcodes"] = int(other.shared_barcodes.max())
N["merged"]["other_pairs_with_shared_content"] = int((other.shared_content_hashes > 0).sum())

# GEO record and files as downloaded
N["geo"] = {
    "counts_bytes": int(inputs.loc["GSE246987_counts.txt.gz", "bytes"]),
    "counts_sha256_prefix": inputs.loc["GSE246987_counts.txt.gz", "sha256"][:8],
    "raw_members": geo["raw_tar_members"], "filelist_members": geo["filelist_members"],
    "sample_records": geo["n_sample_records"], "last_update": geo["series_last_update_date"],
    "counts_last_modified": geo["listing_last_modified"]["GSE246987_counts.txt.gz"],
    "metadata_last_modified": geo["listing_last_modified"]["GSE246987_metadata.txt.gz"],
}

# barcode attribution
cb = ov[ov.block == COPY_BLOCK].copy()
cb["pct_of_file"] = 100 * cb.shared / cb.n_file_barcodes
cb["label"] = [file_key(f) for f in cb.file]
def one(kind, label):
    r = cb[(cb.kind == kind) & (cb.label == label)].iloc[0]
    return {"shared": int(r.shared), "file_barcodes": int(r.n_file_barcodes), "pct_of_file": float(r.pct_of_file)}
N["barcodes"] = {
    "rna_ileum": one("rna", SOURCE_BLOCK), "rna_pouch": one("rna", COPY_BLOCK),
    "tcr_ileum": one("tcr", SOURCE_BLOCK), "tcr_pouch": one("tcr", COPY_BLOCK),
    "bcr_ileum": one("bcr", SOURCE_BLOCK), "bcr_pouch": one("bcr", COPY_BLOCK),
}
N["barcodes"]["block_in_ileum_rna_pct"] = 100 * N["barcodes"]["rna_ileum"]["shared"] / N["merged"]["copy_block_cells"]
oth = cb[~cb.label.isin([COPY_BLOCK, SOURCE_BLOCK])]
N["barcodes"]["other_files_n"] = int(len(oth))
N["barcodes"]["other_files_pct_min"] = round(float(oth.pct_of_file.min()), 1)
N["barcodes"]["other_files_pct_max"] = round(float(oth.pct_of_file.max()), 1)
N["barcodes"]["n_rna_files"] = int((cb.kind == "rna").sum())
N["barcodes"]["n_tcr_files"] = int((cb.kind == "tcr").sum())
N["barcodes"]["n_bcr_files"] = int((cb.kind == "bcr").sum())
# every other block against its own-labelled RNA file
rna_ov = ov[ov.kind == "rna"].copy()
rna_ov["file_label"] = [file_key(f) for f in rna_ov.file]
own = rna_ov[(rna_ov.file_label == rna_ov.block) & (rna_ov.block != COPY_BLOCK)]
N["barcodes"]["other_blocks_fully_in_own_file"] = int((own.shared == own.n_block_cells).sum())
N["barcodes"]["other_blocks"] = int(len(own))

# expression values: median per-cell r
rr["file_label"] = [file_key(f) for f in rr.rna_file]
own_r = rr[(rr.file_label == rr.block)]
oth_r = own_r[own_r.block != COPY_BLOCK]
best = rr.dropna().sort_values("median_cell_r").groupby("block").tail(1).set_index("block")
c_own = rr[(rr.block == COPY_BLOCK) & (rr.file_label == COPY_BLOCK)].iloc[0]
c_ile = rr[(rr.block == COPY_BLOCK) & (rr.file_label == SOURCE_BLOCK)].iloc[0]
N["values"] = {
    "copy_vs_ileum_r": float(c_ile.median_cell_r), "copy_vs_ileum_cells": int(c_ile.cells_used),
    "copy_vs_pouch_r": float(c_own.median_cell_r), "copy_vs_pouch_cells": int(c_own.cells_used),
    "copy_vs_pouch_shared": int(c_own.shared_barcodes),
    "others_own_r_min": float(oth_r.median_cell_r.min()), "others_own_r_max": float(oth_r.median_cell_r.max()),
    "others_best_is_own": int(sum(best.loc[b, "rna_file"] == f for b, f in zip(oth_r.block, oth_r.rna_file))),
    "copy_best_file_is_ileum": bool(best.loc[COPY_BLOCK, "rna_file"] == ILEUM_FILE),
    "max_cells_per_pair": 500,
}

# the per-sample deposits
N["deposits"] = {
    "members": int(len(sha)), "members_sharing_digest": int((sha.n_members_with_this_sha256 > 1).sum()),
    "rna_files": int(len(rf)), "rna_pairs": int(len(rp)), "rna_pairs_sharing_cells": int((rp.shared_cells > 0).sum()),
    "rna_cells_pass_qc": int(rf.n_pass_qc.sum()), "rna_repeated_within": int(rf.repeated_cells_within_file.sum()),
    "vdj_files": int(len(vr)), "vdj_pairs": int(len(vp)), "vdj_pairs_sharing_contigs": int((vp.shared_contigs > 0).sum()),
    "vdj_own_best": int((vr.best_rna == vr.own_rna).sum()), "vdj_own_frac_min": float(vr.own_frac.min()),
    "real_pouch_barcodes": int(rf.loc[POUCH_FILE, "n_barcodes"]), "real_pouch_pass_qc": int(rf.loc[POUCH_FILE, "n_pass_qc"]),
    "ileum_barcodes": int(rf.loc[ILEUM_FILE, "n_barcodes"]),
}

# composition and the published record
c = comp
N["composition"] = {k: c[k] for k in sorted(c) if not isinstance(c[k], list)}
N["composition"]["copy_share_pct"] = 100 * c["copy_share_of_cdp_pouch_cells"]
N["composition"]["max_total_with_real_pouch"] = c["max_total_with_real_pouch"]
for k in [k for k in c if k.startswith("pouch_diff_")]:
    N["composition"][k] = round(c[k], 2)
N["composition"]["loo_min_th17"] = round(c["loo_min_th17"], 3)
N["composition"]["loo_min_inflammatory_monocytes"] = round(c["loo_min_inflammatory_monocytes"], 3)
N["composition"]["contrasts_sign_change_list"] = c["contrasts_sign_change_list"]
N["composition"]["fig3b_discriminating_list"] = c["fig3b_discriminating_list"]
N["composition"]["pouch_p_crossings"] = c["pouch_p_crossings"]
N["composition"]["ileum_p_crossings"] = c["ileum_p_crossings"]
N["composition"]["ileum_p_crossings_n"] = len(c["ileum_p_crossings"])
N["composition"]["pouch_p_crossings_n"] = len(c["pouch_p_crossings"])
f3 = pd.read_csv(RES / "fig3b_vs_release.tsv", sep="\t")
d = f3[f3.discriminating]
N["composition"]["fig3b_ratio_with_copy_min"] = float(d.ratio_with_copy.min())
N["composition"]["fig3b_ratio_with_copy_max"] = float(d.ratio_with_copy.max())
N["composition"]["fig3b_ratio_without_copy_min"] = float(d.ratio_without_copy.min())
N["composition"]["fig3b_ratio_without_copy_max"] = float(d.ratio_without_copy.max())
cvp = pd.read_csv(RES / "compartments_vs_published.tsv", sep="\t")
pc = cvp[cvp.tissue == "pouch"]
N["composition"]["pouch_compartment_shortfall_without_copy_max_pct"] = float(100 * (1 - (pc.release_without_copy / pc.published).min()))
N["composition"]["pouch_compartment_shortfall_without_copy_min_pct"] = float(100 * (1 - (pc.release_without_copy / pc.published).max()))

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps(N, indent=1, sort_keys=True, default=str)[:6000])
