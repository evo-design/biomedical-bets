"""Step 3: collect the numbers shown on the page into numbers.json (reads results/ only)."""
import json

import pandas as pd

from common import HERE, RES, load_json

f = load_json(RES / "variant_facts.json")
anc = pd.read_csv(RES / "gnomad_by_ancestry.tsv", sep="\t")
tx = pd.read_csv(RES / "transcripts_by_acceptor.tsv", sep="\t")
epo = pd.read_csv(RES / "epo_bases.tsv", sep="\t")
js = pd.read_csv(RES / "junction_summary.tsv", sep="\t")


def row(scope, cls=None):
    x = js[(js.scope == scope) & (js["class"].isna() if cls is None else js["class"] == cls)]
    assert len(x) == 1, (scope, cls)
    return x.iloc[0]


num = {
    "gnomad": {k: f[k] for k in ("hom_total", "hom_exp", "hom_oe", "afr_exome_af", "afr_genome_af", "joint_af_all",
                                 "joint_af_min_group", "joint_af_max_nonafr")},
    "gnomad_joint_af": anc[anc.set == "joint"].set_index("group").af.round(6).to_dict(),
    "afr_hom_share": float((lambda r: r.hom / (r.an / 2))(anc[(anc.set == "joint") & (anc.group == "afr")].iloc[0])),
    "afr_hom": int(anc[(anc.set == "joint") & (anc.group == "afr")].hom.iloc[0]),
    "ancestral": f["ancestral_allele"], "shift_nt": f["shift_nt"], "shift_aa": f["shift_nt"] // 3,
    "transcripts": {"mane_acceptor": f["n_tx_mane_acceptor"], "alt_acceptor_protein_coding": f["n_pc_tx_alt_acceptor"]},
    "protein": {k: f["protein"][k] for k in ("mane_len", "alt_len", "lost_first", "lost_last", "lost_residues",
                                              "last_membrane_residue", "n_membrane_segments")},
    "mane_read_share": None,
    "epo": epo.set_index(["set", "species"]).base_plus_strand.to_dict(),
    "junctions": {
        "runs": int(row("runs, any reads").n), "mane_reads": int(row("runs, any reads").mane),
        "alt_reads": int(row("runs, any reads").alt), "alt_over_mane": row("runs, any reads").alt_over_mane,
        "samples_any": int(row("samples, any reads").n),
        "samples_ge_min": int(row("samples >= min reads").n),
        "donors_ge_min": int(row("samples >= min reads").donors),
        "classes_all": {c: {"n": int(row("samples >= min reads", c).n),
                            "share": row("samples >= min reads", c).share}
                        for c in ("MANE only", "mixed", "alternative only")},
        "testis_donors": int(row("testis donors >= min reads").n),
        "testis_alt_over_mane": row("testis donors >= min reads").alt_over_mane,
        "testis_classes": {c: {"n": int(row("testis donors >= min reads", c).n),
                               "median_reads": row("testis donors >= min reads", c).median_total}
                           for c in ("MANE only", "mixed", "alternative only")},
        "donor_consistency": {"n": int(row("donors with >= 2 classified samples").n),
                              "consistent": int(row("donors with >= 2 classified samples").consistent)},
    },
}
r = row("runs, any reads")
num["mane_read_share"] = float(r.mane / (r.mane + r.alt))
num["junctions"]["total_reads"] = int(r.mane + r.alt)
td = pd.read_csv(RES / "junction_testis_donors.tsv", sep="\t")
mx = td[td["class"] == "mixed"]
num["junctions"]["testis_mixed_median_alt_share"] = float(mx.alt_share.median())
num["junctions"]["testis_mixed_alt_share_above_half"] = int((mx.alt_share > 0.5).sum())
num["junctions"]["testis_three_acceptors"] = {
    c: {k: (int(row("testis donors, three acceptors", c)[k]) if k in ("n", "mane", "alt", "fs", "n_alt_share_of_three_le_90")
            else float(row("testis donors, three acceptors", c)[k]))
        for k in ("n", "mane", "alt", "fs", "fs_share", "fs_share_max", "alt_share_of_three_min", "n_alt_share_of_three_le_90")}
    for c in ("MANE only", "mixed", "alternative only")}
ao = num["junctions"]["testis_three_acceptors"]["alternative only"]
num["junctions"]["testis_alt_only_alt_share_of_three"] = ao["alt"] / (ao["mane"] + ao["alt"] + ao["fs"])
h = js[js.scope == "testis donors, Hardy-Weinberg"].iloc[0]
num["junctions"]["testis_hwe"] = {k: float(h[k]) for k in ("q_alt", "aa_obs", "aa_exp", "het_obs", "het_exp", "ref_obs",
                                                           "ref_exp")}
num["epo"] = {f"{a}|{b}": v for (a, b), v in num["epo"].items()}
json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(num, indent=1, default=float))
