#!/usr/bin/env python3
"""Step 02: match TOGA species to AnAge (maximum longevity, adult mass, female maturity) and to tips of the Upham et
al. 2019 mammal time tree.

Output: WORK/species_table_raw.tsv (one row per TOGA species: best contig N50, order, AnAge values, tree tip).
Names are matched by exact binomial, then through a fixed list of 17 synonyms (current name -> AnAge or tree name).
"""
import numpy as np
import pandas as pd

from lglib import ANAGE, TAXO, TOGA, WORK

WORK.mkdir(parents=True, exist_ok=True)
ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t")
an = pd.read_csv(ANAGE, sep="\t", dtype=str)
an = an[an.Class == "Mammalia"].copy()
an["sp"] = an.Genus + " " + an.Species
an["mls"] = pd.to_numeric(an["Maximum longevity (yrs)"], errors="coerce")
an["mass"] = pd.to_numeric(an["Adult weight (g)"], errors="coerce")
an["fmat_days"] = pd.to_numeric(an["Female maturity (days)"], errors="coerce")
an["anage_order"] = an["Order"]
an["anage_family"] = an["Family"]
an["origin"] = an["Specimen origin"]
print("AnAge mammals", len(an), "with MLS", an.mls.notna().sum(), "with MLS+mass", (an.mls.notna() & an.mass.notna()).sum())
tax = pd.read_csv(TAXO)
tax["sp"] = tax.Species_Name.str.replace("_", " ")
tax["msw3"] = tax.MSW3_sciName_matched.astype(str).str.replace("_", " ")

sp = ov.groupby("Species").agg(common=("Common name", "first"), lineage=("Taxonomic Lineage", "first"),
                               n_assemblies=("Assembly name", "nunique"),
                               best_contigN50=("contig N50 (bp)", "max"),
                               assemblies=("Assembly name", lambda x: ",".join(x))).reset_index()
ORD = ("Primates", "Rodentia", "Chiroptera", "Carnivora", "Perissodactyla", "Eulipotyphla", "Lagomorpha", "Pholidota",
       "Scandentia", "Dermoptera", "Proboscidea", "Sirenia", "Hyracoidea", "Tubulidentata", "Macroscelidea",
       "Afrosoricida", "Pilosa", "Cingulata")


def get_order(lineage):
    lin = [t.strip() for t in lineage.split(";")]
    for t in lin:
        if t in ORD:
            return t
    for t in ("Cetacea", "Artiodactyla", "Metatheria", "Prototheria"):
        if t in lin:
            return t
    return "other"


sp["order"] = sp.lineage.apply(get_order)
sp["sp_clean"] = sp.Species.str.replace(r"\s+", " ", regex=True).str.strip()
sp["binom"] = sp.sp_clean.apply(lambda s: " ".join(s.split(" ")[:2]))
ALT = {"Physeter catodon": "Physeter macrocephalus", "Fukomys damarensis": "Cryptomys damarensis",
       "Callithrix pygmaea": "Cebuella pygmaea", "Notamacropus eugenii": "Macropus eugenii",
       "Osphranter rufus": "Macropus rufus", "Erethizon dorsatum": "Erethizon dorsatus",
       "Lagothrix lagotricha": "Lagothrix lagothricha", "Pteropus medius": "Pteropus giganteus",
       "Nannospalax galili": "Spalax ehrenbergi", "Tupaia chinensis": "Tupaia belangeri",
       "Neosciurus carolinensis": "Sciurus carolinensis", "Papio anubis": "Papio hamadryas",
       "Pongo abelii": "Pongo pygmaeus", "Chlorocebus sabaeus": "Chlorocebus aethiops",
       "Lyroderma lyra": "Megaderma lyra", "Equus burchellii": "Equus quagga",
       "Giraffa tippelskirchi": "Giraffa camelopardalis"}
sp["alt"] = sp.binom.map(ALT)
sp["anage_name"] = np.where(sp.binom.isin(set(an.sp)), sp.binom, sp.alt)
cols = ["sp", "mls", "mass", "fmat_days", "Sample size", "Data quality", "anage_order", "anage_family", "origin"]
m = sp.merge(an[cols].drop_duplicates("sp"), left_on="anage_name", right_on="sp", how="left").drop(columns="sp")
tipmap = dict(zip(tax.sp, tax.tiplabel))
tipmap_msw = dict(zip(tax.msw3, tax.tiplabel))
m["upham_tip"] = m.binom.map(tipmap)
miss = m.upham_tip.isna()
m.loc[miss, "upham_tip"] = m.loc[miss, "alt"].map(tipmap)
miss2 = m.upham_tip.isna()
m.loc[miss2, "upham_tip"] = m.loc[miss2, "binom"].map(tipmap_msw)
print("TOGA species", len(m))
print("matched AnAge (MLS present)", m.mls.notna().sum(), "; with mass", (m.mls.notna() & m.mass.notna()).sum())
print("matched tree tip", m.upham_tip.notna().sum())
print("all three", (m.mls.notna() & m.mass.notna() & m.upham_tip.notna()).sum())
m.sort_values("Species").to_csv(WORK / "species_table_raw.tsv", sep="\t", index=False)
