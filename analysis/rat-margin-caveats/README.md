# rat-margin-caveats

Bet: the US labels of vibegron (Gemtesa) and osilodrostat (Isturisa) may give rat safety margins as plain multiples of
human exposure (AUC) without stating that the rat versions of the drugs' targets respond about 78 times (vibegron, β3
adrenergic receptor) and 198 times (osilodrostat, CYP11B1) more weakly than the human targets. The EU vibegron label,
EMA's assessment reports, and both drugs' FDA pharmacology reviews state the gap; EMA corrected the vibegron rat margins
for it (0.12 to 3.5) and the EU label advises against use in pregnancy. Neither osilodrostat label states the gap.

## Inputs (all public; `fetch_data.sh` downloads them to `$BB_DATA/rat-margin-caveats/dl/`)

| Input | Version | Use |
|---|---|---|
| ChEMBL SQLite | release 37 | human and animal potency of vibegron, osilodrostat, dexfadrostat, fadrozole, elagolix |
| DailyMed SPL XML: Gemtesa (vibegron) | version 12, effective 2025-04-01 | rat AUC multiples (8.1, 13.1); potency statements |
| DailyMed SPL XML: Isturisa (osilodrostat) | version 10, effective 2025-11-18 | rat AUC multiples (8.1, 13.1); potency statements |
| DailyMed SPL XML: Orilissa (elagolix) | version 112, effective 2025-12-19 | label known to state a rat potency caveat |
| DailyMed SPL XML: Myrbetriq (mirabegron), Orgovyx (relugolix) | versions 17 and 13 | scanned; no potency statement found; named in the text, not shown in Fig. 1A (rat gaps not established) |
| EMA product information: Obgemsa, Isturisa | current on 2026-12-27 | EU label sections 4.6 and 5.3 |
| EMA assessment reports: EMA/226759/2024 (Obgemsa), EMA/653461/2019 (Isturisa) | as published | corrected margins (Table 3), potency statements |
| EMA risk management plan summary: Obgemsa | current on 2026-12-27 | embryo-fetal risk statement |
| FDA pharmacology reviews: NDA 213006 (vibegron), NDA 212801 (osilodrostat) | 2020 | potency statements, rat ED50 values |

Labels change over time. `results/documents.tsv` records the SPL version, effective date, and sha256 of every file
read; the page reports the versions current on December 27, 2026.

## Run order (from the repository root; every step takes under a minute on one core, no SLURM)

```
bash analysis/rat-margin-caveats/run_all.sh all       # fetch (cached), 01-03, numbers, figure
bash analysis/rat-margin-caveats/run_all.sh figures   # 04-05 only
```

1. `01_chembl_gaps.py`: activities of the five drugs on CYP11B1, CYP11B2, ADRB3, and GNRHR; gaps from human and
   animal values for the same target in the same document with the same activity type, assay type, BioAssay Ontology
   format, cell system, and serum condition (`results/chembl_target_rows.tsv`, `results/fold_gaps.tsv`); the one exception
   is the elagolix binding pair, which used HEK293 cells for the human receptor and CHO cells for the rat one. The pairs are
   listed in the script: for vibegron and osilodrostat they are every such pair in ChEMBL 37; for the comparators they
   are examples from the cited publications (ChEMBL holds further comparator pairs, for example dexfadrostat at mouse
   CYP11B2 in two other publications and elagolix at the monkey GnRH receptor).
2. `02_documents.py`: text of every label and review (SPL XML, or `pdftotext -layout`); exact-phrase search for
   potency and consequence statements plus a broad proximity search ("potency"/"potent" within 25 words of "rat",
   "rodent", or "species"); label multiples checked against their sentences; EMA Table 3 read from the report;
   every passage quoted on the page checked against its document (`results/documents.tsv`, `caveat_hits.tsv`,
   `caveat_matrix.tsv`, `label_multiples.tsv`, `ema_table3.tsv`, `section_checks.tsv`, `quotes.tsv`).
3. `03_margins.py`: potency-adjusted margin = label AUC multiple / rat-to-human potency ratio (78 for vibegron,
   198 for osilodrostat, and 164 or 128 from the values quoted by EMA: rat 410 nM against human 2.5 or 3.2 nM, set once
   in `common.py` and checked against the report text); the six vibegron multiples at doses without adverse findings
   are compared with EMA Table 3 (`results/margins.tsv`; the script fails if any differs at EMA's precision). The US
   vibegron label also gives two rat multiples at doses with adverse findings, 458 (pre- and postnatal study, offspring
   developmental toxicity with maternal toxicity) and 1,867 (female fertility, with general toxicity); these are
   adjusted the same way (5.9 and 24) and have no EMA value. The 1,867-fold arm of the rat embryo-fetal study was
   stopped for maternal toxicity and is not used.
4. `04_numbers.py`: `numbers.json`.
5. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/rat-margin-caveats/`.

Requirements: Python 3 with pandas and matplotlib, and `pdftotext` (poppler) on PATH.

## Controls

- Known caveats are recovered: the scan finds the potency statement in the EU vibegron label, both EMA reports, the
  EMA risk management plan, both FDA reviews, and the US elagolix label. The exact phrases come from these documents,
  so this checks the text extraction; the broad proximity search alone finds 6 of these 7 documents and misses the
  elagolix sentence ("binds poorly"), so the two empty US labels were also read in full.
- Species with human-like potency come out near 1 (rhesus β3 receptor, 0.5-fold without serum, 4.4-fold in 40%
  serum), and related CYP11B inhibitors give gaps of the same order (dexfadrostat 72-fold, fadrozole 32-fold).
- The potency-adjusted vibegron margins reproduce all six of EMA's corrected rat values.

## Limitations

In vitro potency ratios ignore free fraction, receptor number, and metabolites; each gap comes from one publication.
The correction applies only to effects that act through the named target: the osilodrostat liver tumors are
attributed to activation of the constitutive androstane receptor, and the FDA review suggests aromatase inhibition for
some female reproductive findings. Other US labels were not surveyed, so whether omitting species-potency caveats is
common practice is not known.
