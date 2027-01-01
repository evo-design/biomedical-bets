"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd
from Bio import Phylo

from common import HERE, RES, residue_groups

ODONTOCETE_FAMILIES = {"Delphinidae", "Phocoenidae", "Monodontidae", "Ziphiidae", "Physeteridae", "Kogiidae", "Iniidae",
                       "Lipotidae", "Pontoporiidae", "Platanistidae"}

v = json.load(open(RES / "variant_summary.json"))
par = json.load(open(RES / "parsimony_summary.json"))
pg = json.load(open(RES / "pgls_summary.json"))
prot = pd.read_csv(RES / "residues_793.tsv", sep="\t", dtype={"gene_id": str})
gen = pd.read_csv(RES / "genome_residues_793.tsv", sep="\t")
gvp = pd.read_csv(RES / "genome_vs_protein.tsv", sep="\t")
raw = pd.read_csv(RES / "bowhead_raw_check.tsv", sep="\t").iloc[0]
lin = pd.read_csv(RES / "glycine_lineages.tsv", sep="\t")

pv = prot[prot.valid]
gv = gen[gen.valid]
fits = pg["fits"]
n = {}
n["clinvar"] = dict(
    r793g_classification=v["clinvar_R793G"]["classification"], r793g_review=v["clinvar_R793G"]["review"],
    r793g_stars=1, r793g_submissions=v["clinvar_R793G"]["n_submissions"],
    r793g_date_evaluated=v["clinvar_R793G"]["submissions"][0]["date_evaluated"],
    r793g_method=v["clinvar_R793G"]["submissions"][0]["method"], r793g_updated=v["clinvar_R793G"]["updated"],
    r793k_classification=v["clinvar_R793K"]["classification"],
    r793k_submissions=[(s["classification"], s["date_evaluated"]) for s in v["clinvar_R793K"]["submissions"]],
    r793k_mammal_note=v["clinvar_R793K"]["mammal_note_present"],
    rp1_missense_variants=v["clinvar_missense"]["n_missense"], rp1_missense_plp=v["clinvar_missense"]["n_plp"],
    rp1_missense_plp_in_dcx=v["clinvar_missense"]["n_plp_in_dcx"], dcx_first=v["clinvar_missense"]["dcx_span"][0],
    dcx_last=v["clinvar_missense"]["dcx_span"][1], plp_positions=v["clinvar_missense"]["plp_positions"])
g = v["gnomad"]
n["population"] = dict(gnomad_v4_found=g["v4_found"], gnomad_v2_found=g["v2_found"], exac_ac=g["exac_ac"], exac_an=g["exac_an"])
p = v["predictors"]
n["predictors"] = dict(alphamissense=round(p["alphamissense"], 3), alphamissense_class=p["alphamissense_class"],
                       revel=p["revel"], cadd_phred=round(p["cadd_phred"], 1), sift=p["sift"], sift_pred=p["sift_pred"],
                       polyphen=p["polyphen"], polyphen_pred=p["polyphen_pred"])
s, d = v["site"], v["domains"]
n["site"] = dict(plddt=round(s["plddt"], 1), phylop_bases=[round(x, 2) for x in s["phylop_bases"]],
                 phylop_codon_mean=round(s["phylop_codon_mean"], 2), phylop_codon_pct=round(100 * s["phylop_codon_pct"]),
                 am_mean_site=round(s["am_mean_site"], 2), am_mean_pct=round(100 * s["am_mean_pct"]),
                 plddt_dcx_mean=round(d["plddt_dcx_mean"], 1), plddt_rest_mean=round(d["plddt_rest_mean"], 1),
                 am_dcx_mean=round(d["am_dcx_mean"], 2), am_rest_mean=round(d["am_rest_mean"], 2),
                 phylop_dcx_mean=round(d["phylop_dcx_mean"], 2), phylop_rest_mean=round(d["phylop_rest_mean"], 2))
cnt = gv.res793.value_counts()
n["genomes"] = dict(
    n_aligned=int(len(gen)), n_valid=int(len(gv)), n_with_bowhead=par["n_tips_with_bowhead"], n_glycine=par["n_glycine"],
    n_glycine_alignment=int(cnt.get("G", 0)), n_arginine=int(cnt.get("R", 0)), n_lysine=int(cnt.get("K", 0)),
    n_glutamine=int(cnt.get("Q", 0)), n_asparagine=int(cnt.get("N", 0)), n_distinct_residues=int(len(cnt)),
    n_primate=par["n_primate_genomes"], fitch_changes=par["fitch_changes_to_glycine"],
    fitch_changes_without_primates=par["fitch_changes_to_glycine_without_primates"],
    fitch_changes_all_states=par["fitch_changes_all_states"], n_lineages=par["n_glycine_lineages"],
    n_lineages_primate=par["n_glycine_lineages_primate"],
    n_lineages_nonprimate=par["n_glycine_lineages"] - par["n_glycine_lineages_primate"],
    odontocete_genomes=par["odontocete_genomes"], odontocete_glycine=par["odontocete_glycine"],
    glycine_genomes=sorted(gv.genome[gv.res793 == "G"]) + ["Balaena_mysticetus"])
n["proteins"] = dict(n_species=int(len(prot)), n_valid=int(len(pv)), n_glycine=int((pv.res793 == "G").sum()),
                     n_distinct_residues=int(pv.res793.nunique()), concordance_n=int(len(gvp)),
                     concordance_agree=int((gvp.res793_protein == gvp.res793_genome).sum()),
                     glycine_species=sorted(pv.species[pv.res793 == "G"]))
bw = prot[prot.species == "Balaena mysticetus"].iloc[0]
n["bowhead"] = dict(model=bw.accession, model_residue=bw.res793, raw_residue=raw.res793, raw_scaffold=raw.sseqid,
                    raw_identity_pct=round(float(raw.pident)), raw_evalue=float(raw.evalue))
n["pgls"] = dict(n=fits["all species"]["n"], carriers=fits["all species"]["carriers"], t=round(fits["all species"]["t"], 2),
                 p=float(f'{fits["all species"]["p"]:.1e}'), p_without_bowhead=round(fits["without bowhead"]["p"], 2),
                 p_without_cetaceans=round(fits["without cetaceans"]["p"], 2), n_without_cetaceans=fits["without cetaceans"]["n"],
                 carriers_without_cetaceans=fits["without cetaceans"]["carriers"],
                 lr_bowhead=round(pg["LR_bowhead"], 2), lr_right_whale=round(pg["LR_right_whale"], 2),
                 anage_mammals=pg["anage_n_mammals"], n_listed=pg["n_species_listed"])
pgg = json.load(open(RES / "pgls_genomes_summary.json"))
gf = pgg["fits"]
n["pgls_genomes"] = dict(
    n_genomes=pgg["n_genomes"], n_aligned=pgg["n_aligned"], n=gf["all genomes"]["n"], carriers=gf["all genomes"]["carriers"],
    t=round(gf["all genomes"]["t"], 2), p=float(f'{gf["all genomes"]["p"]:.1e}'),
    n_without_bowhead=gf["without bowhead"]["n"], p_without_bowhead=round(gf["without bowhead"]["p"], 3),
    n_without_cetaceans=gf["without cetaceans"]["n"], carriers_without_cetaceans=gf["without cetaceans"]["carriers"],
    p_without_cetaceans=round(gf["without cetaceans"]["p"], 2), n_no_entry=pgg["n_no_entry"],
    n_entry_without_values=pgg["n_entry_without_values"], mapping_used=pgg["mapping_used"],
    glycine_not_used=pgg["glycine_not_used"],
    strict_n=gf["same-species mapping"]["n"], strict_carriers=gf["same-species mapping"]["carriers"],
    strict_p=float(f'{gf["same-species mapping"]["p"]:.1e}'),
    strict_p_without_bowhead=round(gf["same-species mapping, without bowhead"]["p"], 2),
    strict_p_without_cetaceans=round(gf["same-species mapping, without cetaceans"]["p"], 2),
    group_p_max=float(f'{max(v["p"] for k, v in gf.items() if k.startswith("without ") and k not in ("without bowhead", "without cetaceans", "without Baleen whales")):.1e}'),
    p_without_baleen_whales=round(gf["without Baleen whales"]["p"], 3))

# figure 1 and text extras: groups, flanking differences, protein and domain coordinates
res = dict(zip(gv.genome, gv.res793))
res["Balaena_mysticetus"] = "G"
full = Phylo.read(RES / "hg38.447way.scientificNames.nh.txt", "newick")   # UCSC species tree, copied by 03
n["groups"] = {name: dict(n=len([x for x in mem if x in res]),
                          residues={a: sum(res[x] == a for x in mem if x in res) for a in sorted({res[x] for x in mem if x in res})})
               for name, mem in residue_groups(full, res)}
gly = gv[gv.res793 == "G"].copy()
gly["flank_diff"] = gly.nongap_window - gly.ident_window
n["genomes"]["flank_positions"] = 14
n["genomes"]["flank_differences_glycine"] = {r.genome: int(r.flank_diff) for r in gly.itertuples()}
n["bowhead"]["flank_differences"] = int(bw.nongap_window - bw.ident_window)
gib = pv[pv.species == "Hylobates moloch"].iloc[0]
n["proteins"]["javan_gibbon_residue"], n["proteins"]["javan_gibbon_flank_differences"] = gib.res793, int(gib.nongap_window - gib.ident_window)
whale_mole = [int(d) for g, d in zip(gly.genome, gly.flank_diff)
              if g not in ("Hylobates_abbotti", "Papio_kindae", "Ctenodactylus_gundi", "Dasyprocta_punctata")]
whale_mole.append(n["bowhead"]["flank_differences"])
n["genomes"]["flank_differences_whales_molerats_min"] = min(whale_mole)
n["genomes"]["flank_differences_whales_molerats_max"] = max(whale_mole)
n["genomes"]["flank_differences_glycine_nonprimate_min"] = int(gly[~gly.genome.isin(["Hylobates_abbotti", "Papio_kindae"])].flank_diff.min())
n["genomes"]["n_figure_tips"] = 25
n["proteins"]["n_glycine_toothed_whales"] = int(((pv.res793 == "G") & pv.family.isin(ODONTOCETE_FAMILIES)).sum())
uni = json.load(open(RES / "uniprot_P56715.json"))   # UniProt length and domains, written by 04
n["protein"] = dict(length=uni["length"], running_mean_window=15, dcx_domains=uni["domains"])
plp = pd.read_csv(RES / "rp1_missense_plp.tsv", sep="\t")
am = pd.read_csv(RES / "alphamissense_used.tsv", sep="\t")   # AlphaMissense rows used here, written by 04
am_score = dict(zip(am.protein_variant, am.am_pathogenicity))
three = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
         "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
plp["am"] = [am_score[f"{three[r.ref]}{r.pos}{three[r.alt]}"] for r in plp.itertuples()]
dcx_plp = plp[plp.pos <= n["clinvar"]["dcx_last"]]
n["predictors"]["am_plp_dcx_min"] = round(float(dcx_plp.am.min()), 2)
n["predictors"]["am_plp_dcx_max"] = round(float(dcx_plp.am.max()), 2)
other = plp[(plp.pos > n["clinvar"]["dcx_last"]) & (plp.pos != 793)]
n["predictors"]["am_plp_outside_dcx"] = {f"{r.ref}{r.pos}{r.alt}": round(float(r.am), 3) for r in other.itertuples()}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, ensure_ascii=False)
print(json.dumps(n, indent=1, ensure_ascii=False))
