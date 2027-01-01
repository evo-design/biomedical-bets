"""Step 8: collect every number shown on the page into numbers.json (reads results/ only)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402


def py(x):
    return x.item() if hasattr(x, "item") else x


N = {}
S = pd.read_csv(RES / "gene_summary.tsv", sep="\t").iloc[0]
N["gene"] = {k: py(S[k]) for k in S.index}
N["gene"]["n_codons"] = int(S.cds_length // 3)
N["gene"]["oe_lof_2dp"] = round(float(S.oe_lof), 2)

V = pd.read_csv(RES / "homozygote_vetting.tsv", sep="\t").set_index("key")
N["variants"] = {}
for k, r in V.iterrows():
    d = {c: py(r[c]) for c in V.columns if pd.notna(r[c])}
    d["total_ac"] = int(r.exome_ac + r.genome_ac)
    d["het_ab_frac_035_065"] = float(r.het_ab_035_065 / r.het_ab_n)
    d["exome_n"] = int(r.exome_an // 2)
    d["genome_n"] = int(r.genome_an // 2)
    N["variants"][k] = d
N["n_homozygotes"] = int(V.hom.sum())
N["n_variants_with_hom"] = int(len(V))
N["all_pass_vetting"] = bool(V.passes.all())

T = pd.read_csv(RES / "pext_tissues.tsv", sep="\t").set_index("tissue")
N["pext"] = {"region_mean": float(T.region_mean.iloc[0]), "gene_max_region_mean": float(T.gene_max_region_mean.iloc[0]),
             "n_tissues": int(len(T)), "heart_lv": float(T.loc["heart_left_ventricle", "pext"]),
             "heart_aa": float(T.loc["heart_atrial_appendage", "pext"]),
             "muscle": float(T.loc["muscle_skeletal", "pext"]), "testis": float(T.loc["testis", "pext"]),
             "min": float(T.pext.min()), "min_tissue": T.pext.idxmin(),
             "rank_heart_lv": int(list(T.index).index("heart_left_ventricle") + 1)}

G = pd.read_csv(RES / "genebass_summary.tsv", sep="\t").iloc[0]
N["genebass"] = {k: py(G[k]) for k in G.index}

E = pd.read_csv(RES / "gh_expected_homozygotes.tsv", sep="\t").set_index("F")
N["genes_and_health"] = {"expected_hom_F0": float(E.loc[0.0, "expected_hom"]),
                         "expected_hom_F002": float(E.loc[0.02, "expected_hom"]),
                         "expected_hom_F005": float(E.loc[0.05, "expected_hom"]),
                         "p_zero_F002": float(E.loc[0.02, "p_zero"]), "p_zero_F005": float(E.loc[0.05, "p_zero"])}

I = pd.read_csv(RES / "impc.tsv", sep="\t").iloc[0]
N["impc_experiments"] = int(I.impc_experiments)

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
