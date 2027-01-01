# Biomedical Bets

An open catalog of data-driven hypotheses in biomedical research, published at
[bets.evodesign.org](https://bets.evodesign.org). Every bet draws on existing lab and patient data but has not yet been
followed up with new experiments or clinical studies. Each one comes with preliminary evidence and possible future
directions.

This repository holds the code behind every bet. For each one, it has the scripts that download public data and rerun
the analysis, the result tables, the figures, and a file with every number cited on the bet's page. It also has the
text of each bet as it appears on the site.

The bets were proposed, built, and checked by AI agents working under the direction of a researcher in the
[Laboratory of Evolutionary Design](https://evodesign.org/). The
[Methodology](https://bets.evodesign.org/#methods) section of the site describes how they were made. Language models
can misread data or literature in ways that survive review, and none of the bets has yet been tested experimentally,
so each should be treated as preliminary.

```
analysis/<slug>/           code, result tables, cited numbers, and figures for each bet; start with its README.md
content/bets/<slug>.json   the text of each bet as shown on the site
content/tracks.json        the five tracks and the order of the bets in each
shared/                    paths.py (where data lives), figstyle.py (figure style), bibcheck.py (reference checks)
tools/                     check_numbers.py and check_repro.py (see below)
environment.yml            conda environment for the analyses and figures
```

## Bets

Bets are listed by track and position on the site: I, risks and red flags; II, new openings; III, what genes do;
IV, how the body works; and V, a second look.

<!-- bets:start -->
| | Bet | Code |
|---|---|---|
| I.1 | Degrader ligases on 3p | [analysis/degraders-on-3p](analysis/degraders-on-3p) |
| I.2 | ASGPR in human monocytes | [analysis/asgpr-human-monocytes](analysis/asgpr-human-monocytes) |
| I.3 | Knockout metabolic direction | [analysis/knockout-metabolic-direction](analysis/knockout-metabolic-direction) |
| I.4 | DLL3 in brain precursors | [analysis/dll3-opcs](analysis/dll3-opcs) |
| I.5 | A spleen sink for CD8α | [analysis/littoral-cd8](analysis/littoral-cd8) |
| I.6 | p53 state after reprogramming | [analysis/reprogramming-p53-state](analysis/reprogramming-p53-state) |
| I.7 | Cytidine deaminase in myeloid cells | [analysis/myeloid-cytidine-deaminase](analysis/myeloid-cytidine-deaminase) |
| I.8 | Cetartiodactyl HVEM loss | [analysis/cetartiodactyl-hvem-loss](analysis/cetartiodactyl-hvem-loss) |
| I.9 | Soluble ST2 in human capillaries | [analysis/soluble-st2-endothelium](analysis/soluble-st2-endothelium) |
| I.10 | L1-MET in placenta | [analysis/l1-met-placenta](analysis/l1-met-placenta) |
| I.11 | SPP1 alleles and aortic aneurysm | [analysis/spp1-aortic-aneurysm](analysis/spp1-aortic-aneurysm) |
| I.12 | TGFA genetics and fepixnebart | [analysis/tgfa-fepixnebart-joints](analysis/tgfa-fepixnebart-joints) |
| I.13 | GlyT1 in rodent hepatocytes | [analysis/glyt1-rodent-liver](analysis/glyt1-rodent-liver) |
| I.14 | Factor D in human fibroblasts | [analysis/factor-d-fibroblasts](analysis/factor-d-fibroblasts) |
| I.15 | CB1 in human fat vessels | [analysis/cb1-fat-pericytes](analysis/cb1-fat-pericytes) |
| I.16 | CD19-like targets in solid tumors | [analysis/replaceable-lineages](analysis/replaceable-lineages) |
| I.17 | LOXL4 in human, not mouse, MASH | [analysis/loxl4-mash-mice](analysis/loxl4-mash-mice) |
| I.18 | RAMP1 in human leukocytes | [analysis/ramp1-human-leukocytes](analysis/ramp1-human-leukocytes) |
| I.19 | Factor D in granulocytes | [analysis/granulocyte-factor-d](analysis/granulocyte-factor-d) |
| I.20 | EDB in healthy organs | [analysis/fibronectin-edb](analysis/fibronectin-edb) |
| I.21 | Y loss in normal tissue | [analysis/y-loss-normal-tissue](analysis/y-loss-normal-tissue) |
| I.22 | TESPA1 immune trade-off | [analysis/tespa1-autoimmunity](analysis/tespa1-autoimmunity) |
| I.23 | CCL24 in human macrophages | [analysis/ccl24-human-macrophages](analysis/ccl24-human-macrophages) |
| I.24 | *ITGB6* in mouse hearts | [analysis/mouse-heart-itgb6](analysis/mouse-heart-itgb6) |
| I.25 | d16HER2 in the heart | [analysis/d16her2-heart](analysis/d16her2-heart) |
| I.26 | FOLR1 missing from mouse alveoli | [analysis/folr1-mouse-alveoli](analysis/folr1-mouse-alveoli) |
| I.27 | CMTM6 and CD27 | [analysis/cmtm6-cd27](analysis/cmtm6-cd27) |
| I.28 | DPEP1 sparse in human lung | [analysis/dpep1-mouse-lung](analysis/dpep1-mouse-lung) |
| I.29 | PMCA4 in human hearts | [analysis/pmca4-human-heart](analysis/pmca4-human-heart) |
| I.30 | Factor X in human hearts | [analysis/factor-x-heart](analysis/factor-x-heart) |
| I.31 | Metformin and *INSR* splicing | [analysis/metformin-insr-muscle](analysis/metformin-insr-muscle) |
| I.32 | MGST2 in brain vessels | [analysis/mgst2-brain-vessels](analysis/mgst2-brain-vessels) |
| I.33 | RAMP1 in primate hearts | [analysis/ramp1-primate-hearts](analysis/ramp1-primate-hearts) |
| I.34 | ACKR3 in mouse brain vessels | [analysis/ackr3-mouse-brain-vessels](analysis/ackr3-mouse-brain-vessels) |
| I.35 | ART1 missing from human hearts | [analysis/art1-human-heart](analysis/art1-human-heart) |
| I.36 | Rat margins on US labels | [analysis/rat-margin-caveats](analysis/rat-margin-caveats) |
| I.37 | S1PR5 in human CD16 monocytes | [analysis/s1pr5-patrolling-monocytes](analysis/s1pr5-patrolling-monocytes) |
| I.38 | CA-IV shuttles and the eye | [analysis/choroid-ca4](analysis/choroid-ca4) |
| I.39 | CD38 switches lung compartment | [analysis/cd38-lung-endothelium](analysis/cd38-lung-endothelium) |
| I.40 | PMIS2 and male fertility | [analysis/pmis2-frameshift-fathers](analysis/pmis2-frameshift-fathers) |
| I.41 | Integrin α10 in brain vessels | [analysis/itga10-brain-vessels](analysis/itga10-brain-vessels) |
| I.42 | IL-18 receptor on pDCs | [analysis/pdc-il18-receptor](analysis/pdc-il18-receptor) |
| I.43 | Colitis and IL-13Rα2 therapies | [analysis/il13ra2-colitis](analysis/il13ra2-colitis) |
| I.44 | Why AAV trials stop | [analysis/aav-trial-terminations](analysis/aav-trial-terminations) |
| I.45 | ADAMTS5 and hernia risk | [analysis/adamts5-connective-tissue](analysis/adamts5-connective-tissue) |
| I.46 | Kv7 openers and insulin | [analysis/kv7-openers-insulin](analysis/kv7-openers-insulin) |
| I.47 | STK10 loss and lymphocytes | [analysis/stk10-lymphocytes](analysis/stk10-lymphocytes) |
| I.48 | Thin stress-gate margin | [analysis/stress-gate-margin](analysis/stress-gate-margin) |
| I.49 | CD28 on mouse NK cells | [analysis/cd28-mouse-nk](analysis/cd28-mouse-nk) |
| I.50 | FIGNL1 and NBN species gap | [analysis/fignl1-nbn-mouse](analysis/fignl1-nbn-mouse) |
| I.51 | Acss2 and Klb in mouse MASH | [analysis/mash-mouse-acss2-klb](analysis/mash-mouse-acss2-klb) |
| I.52 | PKCβ in human beta cells | [analysis/prkcb-human-beta](analysis/prkcb-human-beta) |
| I.53 | GAT1 in human liver | [analysis/gat1-human-liver](analysis/gat1-human-liver) |
| I.54 | IL-1α in rodent liver | [analysis/il1a-rodent-liver](analysis/il1a-rodent-liver) |
| I.55 | TrkB in human and mouse islets | [analysis/ntrk2-islet-reversal](analysis/ntrk2-islet-reversal) |
| I.56 | RAS and creatine selection | [analysis/ras-creatine-selection](analysis/ras-creatine-selection) |
| I.57 | IL13Rα2 in rodent testes | [analysis/il13ra2-rodent-testis](analysis/il13ra2-rodent-testis) |
| I.58 | ROR1 alveolar pattern reversed in mice | [analysis/ror1-alveolar-reversal](analysis/ror1-alveolar-reversal) |
| I.59 | DLK1 in human beta cells | [analysis/dlk1-human-beta](analysis/dlk1-human-beta) |
| I.60 | GNAS neoantigen prevalence | [analysis/gnas-neojunction](analysis/gnas-neojunction) |
| I.61 | Brain APA and blood pressure | [analysis/enpep-blood-pressure](analysis/enpep-blood-pressure) |
| I.62 | *PDE3B* carriers are no leaner | [analysis/pde3b-human-adiposity](analysis/pde3b-human-adiposity) |
| I.63 | Cav2.1 as an SCLC target | [analysis/lems-antigen-window](analysis/lems-antigen-window) |
| I.64 | Islet receptors under cytokines | [analysis/islet-cytokine-sstr2](analysis/islet-cytokine-sstr2) |
| I.65 | BCMA CAR-T and antiviral titers | [analysis/bcma-antiviral-titers](analysis/bcma-antiviral-titers) |
| I.66 | SEMA6A neo-exon in nerve | [analysis/sema6a-neo-exon](analysis/sema6a-neo-exon) |
| I.67 | SCN1A after infancy | [analysis/scn1a-developing-cortex](analysis/scn1a-developing-cortex) |
| I.68 | HHLA2 rodent tissue switch | [analysis/hhla2-rodent-tissues](analysis/hhla2-rodent-tissues) |
| I.69 | ERK2 as a pathway proxy | [analysis/erk2-mek-proxy](analysis/erk2-mek-proxy) |
| I.70 | Amyloid trial terminations | [analysis/amyloid-trial-terminations](analysis/amyloid-trial-terminations) |
| I.71 | 11β-HSD1 mouse potency | [analysis/hsd1-mouse-potency](analysis/hsd1-mouse-potency) |
| I.72 | PISD and PTEN loss | [analysis/pisd-pten-window](analysis/pisd-pten-window) |
| II.1 | Wild mammal knockouts | [analysis/wild-mammal-knockouts](analysis/wild-mammal-knockouts) |
| II.2 | RAC1 splice-junction gate | [analysis/splice-junction-gates](analysis/splice-junction-gates) |
| II.3 | GPI in complex I-low cancers | [analysis/gpi-complex-i](analysis/gpi-complex-i) |
| II.4 | ALK7 as a fat-cell address | [analysis/alk7-adipocyte-address](analysis/alk7-adipocyte-address) |
| II.5 | Interferon-gated islet payloads | [analysis/gbp1-islet-switch](analysis/gbp1-islet-switch) |
| II.6 | ZIP10 as a brain shuttle | [analysis/zip10-brain-shuttle](analysis/zip10-brain-shuttle) |
| II.7 | PLOD2 and osteoarthritis | [analysis/plod2-osteoarthritis](analysis/plod2-osteoarthritis) |
| II.8 | VEGFR3 drugs and lymphedema | [analysis/vegfr3-lymphoedema](analysis/vegfr3-lymphoedema) |
| II.9 | Human CAPN2 knockouts | [analysis/capn2-human-knockouts](analysis/capn2-human-knockouts) |
| II.10 | THE1C-SLC13A3 in melanoma | [analysis/the1c-slc13a3](analysis/the1c-slc13a3) |
| II.11 | PGP and respiration defects | [analysis/pgp-oxphos-defects](analysis/pgp-oxphos-defects) |
| II.12 | ICAM-1 loss and tonsil disease | [analysis/icam1-tonsil](analysis/icam1-tonsil) |
| II.13 | *IL18BP* as an attack gate | [analysis/il18bp-attack-locus](analysis/il18bp-attack-locus) |
| II.14 | Paralogs after arm loss | [analysis/arm-loss-paralogs](analysis/arm-loss-paralogs) |
| II.15 | TIMM21 loss and ATP synthase | [analysis/timm21-atp-synthase](analysis/timm21-atp-synthase) |
| II.16 | JNK3 in IPF lung fibroblasts | [analysis/jnk3-ipf-fibroblasts](analysis/jnk3-ipf-fibroblasts) |
| II.17 | Ribociclib and Nectin-4 | [analysis/ribociclib-nectin4](analysis/ribociclib-nectin4) |
| II.18 | Hidden last exons | [analysis/polya-brakes](analysis/polya-brakes) |
| II.19 | PAFAH1B2 and GARP loss | [analysis/pafah1b2-garp](analysis/pafah1b2-garp) |
| II.20 | *G6PC2* loss in voles | [analysis/vole-g6pc2-loss](analysis/vole-g6pc2-loss) |
| II.21 | TMEM39A loss and PIGO deficiency | [analysis/tmem39a-pigo](analysis/tmem39a-pigo) |
| II.22 | FOCAD loss, MSI, and PELO | [analysis/pelo-focad-msi](analysis/pelo-focad-msi) |
| II.23 | ACSF3 loss and ATP synthase | [analysis/acsf3-atp-synthase](analysis/acsf3-atp-synthase) |
| II.24 | Astrocyte element near SLC7A11 | [analysis/slc7a11-astrocyte-element](analysis/slc7a11-astrocyte-element) |
| II.25 | Guinea pig DcR3 | [analysis/guinea-pig-dcr3](analysis/guinea-pig-dcr3) |
| II.26 | Factor B after RAS blockade | [analysis/cfb-ras-inhibitors](analysis/cfb-ras-inhibitors) |
| II.27 | Low MYH10 and MYH9 dependency | [analysis/myh10-myh9](analysis/myh10-myh9) |
| II.28 | Human CPT1B knockouts | [analysis/cpt1b-human-knockouts](analysis/cpt1b-human-knockouts) |
| II.29 | Human FBXW8 knockouts | [analysis/fbxw8-human-knockouts](analysis/fbxw8-human-knockouts) |
| II.30 | Allele-subtracting LOH sensor | [analysis/loh-allele-sensor](analysis/loh-allele-sensor) |
| II.31 | ITGA3 and TEAD inhibitors | [analysis/itga3-tead-marker](analysis/itga3-tead-marker) |
| III.1 | DMBT1 membrane tail in humans | [analysis/dmbt1-tail-splice](analysis/dmbt1-tail-splice) |
| III.2 | LYPLAL1 frees ethylmalonate | [analysis/lyplal1-ethylmalonate](analysis/lyplal1-ethylmalonate) |
| III.3 | Poison exons absorb extra copies | [analysis/poison-exon-dosage](analysis/poison-exon-dosage) |
| III.4 | PRC2 drift in post-mitotic tissue | [analysis/prc2-drift-postmitotic](analysis/prc2-drift-postmitotic) |
| III.5 | NAPRT and imidazoleacetate | [analysis/naprt-imidazoleacetate](analysis/naprt-imidazoleacetate) |
| III.6 | Aging and cortical development windows | [analysis/cortex-aging-windows](analysis/cortex-aging-windows) |
| III.7 | Neurodegeneration and primate DNA | [analysis/neurodegeneration-primate-constraint](analysis/neurodegeneration-primate-constraint) |
| III.8 | PLEKHH3 with PTEN | [analysis/plekhh3-pten](analysis/plekhh3-pten) |
| III.9 | CBS in primate kidneys | [analysis/cbs-primate-kidney](analysis/cbs-primate-kidney) |
| III.10 | ZNF638, NCOA5, and DR5 | [analysis/znf638-ncoa5-dr5](analysis/znf638-ncoa5-dr5) |
| III.11 | GPR1 and plasma CCL28 | [analysis/gpr1-ccl28](analysis/gpr1-ccl28) |
| III.12 | ALK2 in human liver | [analysis/alk2-hepatocyte-ratio](analysis/alk2-hepatocyte-ratio) |
| III.13 | Mediator knockdown and interferon genes | [analysis/mediator-knockdown-isgs](analysis/mediator-knockdown-isgs) |
| III.14 | GOLT1B and Golgi-to-ER return | [analysis/golt1b-retrograde](analysis/golt1b-retrograde) |
| III.15 | Factor VIII in heart vessels | [analysis/f8-heart-endothelium](analysis/f8-heart-endothelium) |
| III.16 | Factor X in human monocytes | [analysis/factor-x-monocytes](analysis/factor-x-monocytes) |
| III.17 | A protein placentals lost | [analysis/nell3-placental-loss](analysis/nell3-placental-loss) |
| III.18 | AFG3L2 species gap | [analysis/afg3l2-species-gap](analysis/afg3l2-species-gap) |
| III.19 | KYAT3 and methionine salvage | [analysis/kyat3-hmtb](analysis/kyat3-hmtb) |
| III.20 | CPZ and SOD3's tail | [analysis/cpz-sod3-tail](analysis/cpz-sod3-tail) |
| III.21 | ZNF675 and carnosinase-1 | [analysis/znf675-carnosinase](analysis/znf675-carnosinase) |
| III.22 | TSPAN14 and type-I proteins | [analysis/tspan14-type1-proteins](analysis/tspan14-type1-proteins) |
| III.23 | AKR1A1 and blood polyols | [analysis/akr1a1-polyols](analysis/akr1a1-polyols) |
| III.24 | Alu chromatin in 3PN embryos | [analysis/triploid-embryo-alu](analysis/triploid-embryo-alu) |
| III.25 | TM9SF3 and the COG tether | [analysis/tm9sf3-cog](analysis/tm9sf3-cog) |
| III.26 | Ceruloplasmin in ear cartilage | [analysis/ceruloplasmin-ear-cartilage](analysis/ceruloplasmin-ear-cartilage) |
| III.27 | Norepinephrine transporter in lung veins | [analysis/rodent-lung-net](analysis/rodent-lung-net) |
| III.28 | NR2C2AP and Elongator | [analysis/nr2c2ap-elongator](analysis/nr2c2ap-elongator) |
| III.29 | ADH1A and gluconate | [analysis/adh1a-gluconate](analysis/adh1a-gluconate) |
| III.30 | GDAP2 and retromer | [analysis/gdap2-retromer](analysis/gdap2-retromer) |
| III.31 | C3orf85 and HDL cholesterol | [analysis/c3orf85-hdl](analysis/c3orf85-hdl) |
| III.32 | TMEM8B and RGMA | [analysis/tmem8b-rgma](analysis/tmem8b-rgma) |
| III.33 | PGAP6 and plasma GPI proteins | [analysis/pgap6-gpi-release](analysis/pgap6-gpi-release) |
| III.34 | SCARA5 and plasma tenascins | [analysis/scara5-tenascin](analysis/scara5-tenascin) |
| III.35 | NQO2 and urinary pterins | [analysis/nqo2-pterins](analysis/nqo2-pterins) |
| III.36 | ALDH16A1 holds DERA | [analysis/aldh16a1-dera](analysis/aldh16a1-dera) |
| III.37 | RAMP3 in human liver vessels | [analysis/ramp3-liver-endothelium](analysis/ramp3-liver-endothelium) |
| III.38 | TMEM16A in human liver | [analysis/ano1-human-liver](analysis/ano1-human-liver) |
| III.39 | PIGC and plasma GPI proteins | [analysis/pigc-gpi-proteins](analysis/pigc-gpi-proteins) |
| III.40 | M3 receptor RNA by compartment | [analysis/chrm3-striosome](analysis/chrm3-striosome) |
| III.41 | 6q loss and DDX24 | [analysis/ddx24-6q-dosage](analysis/ddx24-6q-dosage) |
| III.42 | Shared oligodendrocyte aging genes | [analysis/oligo-aging-genes](analysis/oligo-aging-genes) |
| III.43 | TRIM58 allele and dynein | [analysis/trim58-dynein](analysis/trim58-dynein) |
| III.44 | HERC1 variant and PAPS synthases | [analysis/herc1-papss](analysis/herc1-papss) |
| III.45 | BTBD9 and ARHGAP21 | [analysis/btbd9-arhgap21](analysis/btbd9-arhgap21) |
| III.46 | ALOX15B lost in bats | [analysis/bat-alox15b-loss](analysis/bat-alox15b-loss) |
| III.47 | NT5C and orotidine | [analysis/nt5c-orotidine](analysis/nt5c-orotidine) |
| III.48 | OR5M3 and pineapple smell | [analysis/or5m3-pineapple](analysis/or5m3-pineapple) |
| III.49 | SLC6A13 poison exon | [analysis/slc6a13-poison-exon](analysis/slc6a13-poison-exon) |
| III.50 | Sulfated bile acids at 17q11.2 | [analysis/sulfated-bile-haplotype](analysis/sulfated-bile-haplotype) |
| III.51 | MANBAL and TMTC3 | [analysis/manbal-tmtc3](analysis/manbal-tmtc3) |
| III.52 | TMEM60 with TMEM203 | [analysis/tmem60-tmem203](analysis/tmem60-tmem203) |
| III.53 | RASGEF1C in microglia | [analysis/rasgef1c-microglia](analysis/rasgef1c-microglia) |
| III.54 | IGIP in arrested fibroblasts | [analysis/igip-fibroblast-arrest](analysis/igip-fibroblast-arrest) |
| III.55 | FMO3 in fat precursors | [analysis/fmo3-visceral-precursors](analysis/fmo3-visceral-precursors) |
| III.56 | Myeloid CD80 at 3p21.1 | [analysis/cd80-myeloid-3p21](analysis/cd80-myeloid-3p21) |
| III.57 | ADGRL2 and plasma FLRT2 | [analysis/adgrl2-flrt2](analysis/adgrl2-flrt2) |
| III.58 | ITFG1 follows ATP9A | [analysis/atp9a-itfg1](analysis/atp9a-itfg1) |
| III.59 | FMO3 exon 6 skipping | [analysis/fmo3-exon6-skip](analysis/fmo3-exon6-skip) |
| III.60 | *C2orf76* in plasma-cell clones | [analysis/c2orf76-myeloma-clones](analysis/c2orf76-myeloma-clones) |
| III.61 | RNASEK variant and V-ATPase assembly | [analysis/tmem199-ccdc115](analysis/tmem199-ccdc115) |
| III.62 | p53 H214Q across species | [analysis/tp53-h214q](analysis/tp53-h214q) |
| III.63 | GCK Arg63Cys and GKRP | [analysis/gck-arg63-gkrp](analysis/gck-arg63-gkrp) |
| III.64 | SLC52A1 and polyamine catabolites | [analysis/slc52a1-acisoga](analysis/slc52a1-acisoga) |
| III.65 | BTNL9 in cultured brain endothelium | [analysis/btnl9-cultured-brain-endothelium](analysis/btnl9-cultured-brain-endothelium) |
| III.66 | PAFAH subunit switch | [analysis/pafah-subunit-switch](analysis/pafah-subunit-switch) |
| III.67 | CFAP298 and RNA polymerase II | [analysis/cfap298-pol2](analysis/cfap298-pol2) |
| III.68 | FAM151A knockouts in gnomAD | [analysis/fam151a-zygotic-knockouts](analysis/fam151a-zygotic-knockouts) |
| III.69 | Two CST7 genes in spiny mice | [analysis/spiny-mouse-cst7](analysis/spiny-mouse-cst7) |
| IV.1 | Protective age changes | [analysis/age-protein-directions](analysis/age-protein-directions) |
| IV.2 | DcR3 loss and lifespan | [analysis/dcr3-lifespan](analysis/dcr3-lifespan) |
| IV.3 | COL9A3 and retinal detachment | [analysis/col9a3-retinal-detachment](analysis/col9a3-retinal-detachment) |
| IV.4 | Half a G-CSF receptor | [analysis/csf3r-carrier-neutrophils](analysis/csf3r-carrier-neutrophils) |
| IV.5 | A parathyroid risk haplotype | [analysis/parathyroid-1p32](analysis/parathyroid-1p32) |
| IV.6 | TMPRSS6 carriers and anemia | [analysis/tmprss6-carriers](analysis/tmprss6-carriers) |
| IV.7 | MRC1 and plasma glycoproteins | [analysis/mrc1-glycoprotein-hub](analysis/mrc1-glycoprotein-hub) |
| IV.8 | FAM117B and cystatin C | [analysis/fam117b-cystatin-c](analysis/fam117b-cystatin-c) |
| IV.9 | Lost genes and lifespan | [analysis/lost-genes-lifespan](analysis/lost-genes-lifespan) |
| IV.10 | AGTR2, pregnancy length, and hernia | [analysis/agtr2-hernia-gestation](analysis/agtr2-hernia-gestation) |
| IV.11 | FGL1 frameshift in preeclampsia | [analysis/fgl1-preeclampsia](analysis/fgl1-preeclampsia) |
| IV.12 | ARHGAP36 in aging muscle | [analysis/arhgap36-fetal-muscle](analysis/arhgap36-fetal-muscle) |
| IV.13 | CD163L1 and leaked enzymes | [analysis/cd163l1-leaked-enzymes](analysis/cd163l1-leaked-enzymes) |
| IV.14 | Gallstone risk and gut proteins | [analysis/gallstone-gut-proteins](analysis/gallstone-gut-proteins) |
| IV.15 | PTER haplotype, CSF against plasma | [analysis/pter-csf-plasma](analysis/pter-csf-plasma) |
| IV.16 | Coenzyme A in aged muscle | [analysis/aged-muscle-coa](analysis/aged-muscle-coa) |
| IV.17 | Vitamin D alleles and prescriptions | [analysis/vitamin-d-prescriptions](analysis/vitamin-d-prescriptions) |
| IV.18 | LRRN3 and thymic output | [analysis/lrrn3-thymic-emigrants](analysis/lrrn3-thymic-emigrants) |
| IV.19 | TADA1 and platelet size | [analysis/tada1-platelets](analysis/tada1-platelets) |
| IV.20 | Fat beta-klotho by weight-loss phase | [analysis/adipose-klb](analysis/adipose-klb) |
| IV.21 | Coupled organ age gaps | [analysis/organ-clock-coupling](analysis/organ-clock-coupling) |
| IV.22 | MYL7 and heart rate | [analysis/myl7-heart-rate](analysis/myl7-heart-rate) |
| IV.23 | SLC25A34 and blood alanine | [analysis/slc25a34-alanine](analysis/slc25a34-alanine) |
| IV.24 | SLFN14 truncations and platelet size | [analysis/slfn14-truncations](analysis/slfn14-truncations) |
| IV.25 | PCYOX1 and plasma FAD | [analysis/pcyox1-plasma-fad](analysis/pcyox1-plasma-fad) |
| IV.26 | Ovary genes after menopause | [analysis/postmenopausal-ovary-genes](analysis/postmenopausal-ovary-genes) |
| IV.27 | WDR6 loss and body size | [analysis/wdr6-height](analysis/wdr6-height) |
| IV.28 | TMEM174 and urate | [analysis/tmem174-urate](analysis/tmem174-urate) |
| IV.29 | DR4 and soluble CD21 | [analysis/dr4-soluble-cd21](analysis/dr4-soluble-cd21) |
| IV.30 | DR3 and lysosomal proteins | [analysis/dr3-lysosomal-proteins](analysis/dr3-lysosomal-proteins) |
| IV.31 | TPK1 and blood pyruvate | [analysis/tpk1-pyruvate](analysis/tpk1-pyruvate) |
| IV.32 | UGGT2 loss and height | [analysis/uggt2-height](analysis/uggt2-height) |
| IV.33 | MSR1 and spinal-fluid C1QTNF5 | [analysis/msr1-csf-c1qtnf5](analysis/msr1-csf-c1qtnf5) |
| IV.34 | Young red cells without hemolysis | [analysis/r3hdm4-reticulocytes](analysis/r3hdm4-reticulocytes) |
| IV.35 | ATP13A1 and platelet count | [analysis/atp13a1-platelets](analysis/atp13a1-platelets) |
| IV.36 | FMO3 rises with age | [analysis/fmo3-age-rise](analysis/fmo3-age-rise) |
| IV.37 | Amylin RNA and age | [analysis/iapp-insulin-aging](analysis/iapp-insulin-aging) |
| IV.38 | Pouch sulfate transporter | [analysis/pouch-sulfate-transporter](analysis/pouch-sulfate-transporter) |
| IV.39 | NOX4, pulse pressure, and MERTK | [analysis/nox4-pulse-mertk](analysis/nox4-pulse-mertk) |
| IV.40 | B12 alleles, prescriptions, and supplements | [analysis/b12-prescription-fields](analysis/b12-prescription-fields) |
| IV.41 | ATG4C, liver enzymes, and SHBG | [analysis/atg4c-liver-shbg](analysis/atg4c-liver-shbg) |
| IV.42 | 22q11.2 deletions in blood RNA | [analysis/22q11-blood-score](analysis/22q11-blood-score) |
| IV.43 | THBS3 and body fat | [analysis/thbs3-body-fat](analysis/thbs3-body-fat) |
| IV.44 | *JAML* splice allele and neutrophils | [analysis/jaml-splice-neutrophils](analysis/jaml-splice-neutrophils) |
| IV.45 | PAQR7 Gly272Arg and PI | [analysis/paqr7-gly272arg](analysis/paqr7-gly272arg) |
| IV.46 | CKAP2L dose and platelet size | [analysis/ckap2l-platelet-volume](analysis/ckap2l-platelet-volume) |
| IV.47 | SBNO2 and white cells | [analysis/sbno2-white-cells](analysis/sbno2-white-cells) |
| IV.48 | Citrate and glucose part ways | [analysis/citrate-glucose-split](analysis/citrate-glucose-split) |
| V.1 | Impossible survival numbers | [analysis/impossible-survival-numbers](analysis/impossible-survival-numbers) |
| V.2 | BrainSpan fetal copies | [analysis/brainspan-fetal-copies](analysis/brainspan-fetal-copies) |
| V.3 | A one-donor heart signal | [analysis/one-donor-heart](analysis/one-donor-heart) |
| V.4 | MAIA and human eggs | [analysis/maia-egg-receptor](analysis/maia-egg-receptor) |
| V.5 | Compara mouse gaps | [analysis/compara-mouse-gaps](analysis/compara-mouse-gaps) |
| V.6 | Drugs versus knockdowns | [analysis/drug-knockdown-match](analysis/drug-knockdown-match) |
| V.7 | GPT haplotype and ALT | [analysis/gpt-alt-ast](analysis/gpt-alt-ast) |
| V.8 | Long genes in an aging atlas | [analysis/tms-young-cohort](analysis/tms-young-cohort) |
| V.9 | Uncertain-variant partners | [analysis/clinvar-vus-partners](analysis/clinvar-vus-partners) |
| V.10 | Mammal-carried missense variants | [analysis/mammal-carried-missense](analysis/mammal-carried-missense) |
| V.11 | Primate phyloP artifacts | [analysis/primate-phylop-paralogs](analysis/primate-phylop-paralogs) |
| V.12 | Factor IX assay artifact | [analysis/factor-ix-malmo](analysis/factor-ix-malmo) |
| V.13 | Short-read junction loss | [analysis/short-read-neojunctions](analysis/short-read-neojunctions) |
| V.14 | Species potency gaps in ChEMBL | [analysis/chembl-species-gaps](analysis/chembl-species-gaps) |
| V.15 | MTAP RNA and tumor purity | [analysis/mtap-purity](analysis/mtap-purity) |
| V.16 | *CD33* evidence from *Siglecf* | [analysis/cd33-siglecf-evidence](analysis/cd33-siglecf-evidence) |
| V.17 | Contactin-2 colocalization sign | [analysis/cntn2-coloc-sign](analysis/cntn2-coloc-sign) |
| V.18 | MFSD2B haplotype and HbA1c | [analysis/mfsd2b-hba1c](analysis/mfsd2b-hba1c) |
| V.19 | *Pnpla3* exon lost in C57BL/6 | [analysis/pnpla3-b6-exon](analysis/pnpla3-b6-exon) |
| V.20 | Genes lost to readthroughs | [analysis/readthrough-undercount](analysis/readthrough-undercount) |
| V.21 | A misplaced diabetes signal | [analysis/angpt2-diabetes-artefact](analysis/angpt2-diabetes-artefact) |
| V.22 | False losses in a polecat genome | [analysis/polecat-false-losses](analysis/polecat-false-losses) |
| V.23 | Outdated reagent names | [analysis/somascan-legacy-names](analysis/somascan-legacy-names) |
| V.24 | DLK1 and clock age | [analysis/dlk1-clock-age](analysis/dlk1-clock-age) |
| V.25 | Senescence scores and myeloid cells | [analysis/sasp-myeloid-aging](analysis/sasp-myeloid-aging) |
| V.26 | RPL22 neoantigen specificity | [analysis/rpl22-neojunction](analysis/rpl22-neojunction) |
| V.27 | GMIP guide silences MRPS33 | [analysis/gmip-guide-mrps33](analysis/gmip-guide-mrps33) |
| V.28 | False losses in fragmented genomes | [analysis/toga-fragmented-losses](analysis/toga-fragmented-losses) |
| V.29 | HHLA2-TMIGD2 co-loss | [analysis/hhla2-tmigd2-coloss](analysis/hhla2-tmigd2-coloss) |
| V.30 | Rodent lifespan gene counts | [analysis/rodent-lifespan-genes](analysis/rodent-lifespan-genes) |
| V.31 | Antithrombin Basel and stroke | [analysis/antithrombin-basel](analysis/antithrombin-basel) |
| V.32 | RHOQ guides cut copies | [analysis/rhoq-retrocopy-guides](analysis/rhoq-retrocopy-guides) |
| V.33 | Genetics of blood-CSF coupling | [analysis/csf-coupling-genetics](analysis/csf-coupling-genetics) |
| V.34 | PTER RNA in cortex | [analysis/pter-cortex-antisense](analysis/pter-cortex-antisense) |
| V.35 | Bowhead leverage in longevity scans | [analysis/bowhead-leverage](analysis/bowhead-leverage) |
| V.36 | Azurocidin lost in bats and dogs | [analysis/bat-azurocidin-loss](analysis/bat-azurocidin-loss) |
| V.37 | Zoo necropsy names | [analysis/zoo-necropsy-names](analysis/zoo-necropsy-names) |
| V.38 | Natural skipping misses targets | [analysis/natural-skip-screen](analysis/natural-skip-screen) |
| V.39 | NY-ESO-1 blind spot | [analysis/nyeso1-atlas-blindspot](analysis/nyeso1-atlas-blindspot) |
| V.40 | A size-skewed protein hotspot | [analysis/ninj1-small-proteins](analysis/ninj1-small-proteins) |
| V.41 | Palbociclib and surgical sampling | [analysis/palbociclib-surgical-sampling](analysis/palbociclib-surgical-sampling) |
| V.42 | Unspliced RNA follows the pool | [analysis/onek1k-unspliced-pools](analysis/onek1k-unspliced-pools) |
| V.43 | Swapped oxygen screens | [analysis/orcs-oxygen-swap](analysis/orcs-oxygen-swap) |
| V.44 | Anti-IL-1α and Olink | [analysis/anti-il1a-olink](analysis/anti-il1a-olink) |
| V.45 | Mole-rat gene-loss calls | [analysis/mole-rat-loss-calls](analysis/mole-rat-loss-calls) |
| V.46 | Knockdowns of absent genes | [analysis/orion-expression-floor](analysis/orion-expression-floor) |
| V.47 | TMSB10 guide silences HMGCR | [analysis/tmsb10-guide-hmgcr](analysis/tmsb10-guide-hmgcr) |
| V.48 | Rhineland PI loci | [analysis/rhineland-pi-loci](analysis/rhineland-pi-loci) |
| V.49 | Heart interferon by region | [analysis/heart-interferon-cohorts](analysis/heart-interferon-cohorts) |
| V.50 | Calibrating single-cell safety flags | [analysis/safe-antigen-calibration](analysis/safe-antigen-calibration) |
| V.51 | MS panel tracks bands | [analysis/ms-panel-ocb](analysis/ms-panel-ocb) |
| V.52 | NK genes track capillaries | [analysis/ipf-nk-capillary](analysis/ipf-nk-capillary) |
| V.53 | *Olfml1* truncated in C57BL/6 | [analysis/olfml1-b6-truncation](analysis/olfml1-b6-truncation) |
| V.54 | Copied validation arrays | [analysis/alzheimer-twin-arrays](analysis/alzheimer-twin-arrays) |
| V.55 | Fly aging atlas runs | [analysis/fly-atlas-age-runs](analysis/fly-atlas-age-runs) |
| V.56 | APOH variant and lifespan | [analysis/apoh-missense-lifespan](analysis/apoh-missense-lifespan) |
| V.57 | Cathepsin H and coronary risk | [analysis/ctsh-coronary-locus](analysis/ctsh-coronary-locus) |
| V.58 | Dual-receptor nuclei are not hybrids | [analysis/dual-receptor-nuclei](analysis/dual-receptor-nuclei) |
| V.59 | Ceruloplasmin and NMR histidine | [analysis/cp-histidine-nmr](analysis/cp-histidine-nmr) |
| V.60 | Alzheimer array sex labels | [analysis/alzheimer-array-sex-labels](analysis/alzheimer-array-sex-labels) |
| V.61 | Islet FMO3 in stellate cells | [analysis/fmo3-islet-stroma](analysis/fmo3-islet-stroma) |
| V.62 | RNF113A mouse pairing | [analysis/rnf113a-ortholog-pairing](analysis/rnf113a-ortholog-pairing) |
| V.63 | DRB1*13 and arthritis | [analysis/dr13-ra-pleiotropy](analysis/dr13-ra-pleiotropy) |
| V.64 | LTR10F in colonocytes | [analysis/ltr10f-colonocytes](analysis/ltr10f-colonocytes) |
| V.65 | SINUS-52 placebo reference | [analysis/sinus52-placebo-reference](analysis/sinus52-placebo-reference) |
| V.66 | LDLR Leu164Pro | [analysis/ldlr-leu164pro](analysis/ldlr-leu164pro) |
| V.67 | SLC6A19 alleles and red-cell width | [analysis/slc6a19-allele-series](analysis/slc6a19-allele-series) |
| V.68 | Clock bias after reprogramming | [analysis/oskm-clock-polarity](analysis/oskm-clock-polarity) |
| V.69 | TEAD score and fibroblasts | [analysis/tead-score-stroma](analysis/tead-score-stroma) |
| V.70 | VWA1 and IBD genetics | [analysis/vwa1-ibd](analysis/vwa1-ibd) |
| V.71 | Lost decimal points in ORCS | [analysis/orcs-decimal-loss](analysis/orcs-decimal-loss) |
| V.72 | Overcalled RP1 variant | [analysis/rp1-arg793gly](analysis/rp1-arg793gly) |
| V.73 | EBF3 upstream donor | [analysis/ebf3-upstream-donor](analysis/ebf3-upstream-donor) |
| V.74 | Aptamer-only spinal-fluid hubs | [analysis/csf-aptamer-hubs](analysis/csf-aptamer-hubs) |
| V.75 | Borrowed burden signals | [analysis/burden-linkage-artefacts](analysis/burden-linkage-artefacts) |
| V.76 | TMPRSS6 allele and oral iron | [analysis/tmprss6-oral-iron](analysis/tmprss6-oral-iron) |
| V.77 | 6-Bromotryptophan and TXNDC16 | [analysis/bromotryptophan-txndc16](analysis/bromotryptophan-txndc16) |
| V.78 | ZFP36L1 listing error | [analysis/zfp36l1-paralog-listing](analysis/zfp36l1-paralog-listing) |
| V.79 | Swapped biopsy labels | [analysis/ileum-colon-swaps](analysis/ileum-colon-swaps) |
| V.80 | *TRIM10* loss and reticulocytes | [analysis/trim10-reticulocyte-direction](analysis/trim10-reticulocyte-direction) |
| V.81 | Cancer table codebook | [analysis/vertebrate-cancer-codebook](analysis/vertebrate-cancer-codebook) |
| V.82 | CATSPER2 splice switch | [analysis/catsper2-splice-switch](analysis/catsper2-splice-switch) |
| V.83 | Cytoplasmic ANA and globulin | [analysis/cytoplasmic-ana-globulin](analysis/cytoplasmic-ana-globulin) |
| V.84 | VCP R95H in other mammals | [analysis/vcp-r95h-penetrance](analysis/vcp-r95h-penetrance) |
| V.85 | Pouch sample copy | [analysis/pouch-ileum-copy](analysis/pouch-ileum-copy) |
| V.86 | Swapped TNF-blocker visits | [analysis/synovium-visit-swap](analysis/synovium-visit-swap) |
| V.87 | Epiregulin in processed monocytes | [analysis/monocyte-ereg-handling](analysis/monocyte-ereg-handling) |
| V.88 | Lupus neutrophil data records | [analysis/lupus-neutrophil-series](analysis/lupus-neutrophil-series) |
| V.89 | Pancreas Visium file swaps | [analysis/pancreas-visium-swaps](analysis/pancreas-visium-swaps) |
| V.90 | Fatty acids and the catheter arm | [analysis/catheter-arm-fatty-acids](analysis/catheter-arm-fatty-acids) |
| V.91 | Alternate-locus zeros | [analysis/alt-locus-zeros](analysis/alt-locus-zeros) |
| V.92 | VAP-1 diabetes signal | [analysis/aoc3-diabetes-linkage](analysis/aoc3-diabetes-linkage) |
| V.93 | ASCL1 in aging cortex | [analysis/ascl1-aging-cortex](analysis/ascl1-aging-cortex) |
| V.94 | Porpoise in cancer scans | [analysis/porpoise-cancer-scans](analysis/porpoise-cancer-scans) |
| V.95 | Parabiosis array chips | [analysis/parabiosis-chip-layout](analysis/parabiosis-chip-layout) |
| V.96 | Fly-mouse aging agreement | [analysis/fly-mouse-aging-agreement](analysis/fly-mouse-aging-agreement) |
| V.97 | MHC genes and cancer | [analysis/mhc-cancer-outliers](analysis/mhc-cancer-outliers) |
| V.98 | Dsc3 knockout lethality | [analysis/dsc3-preimplantation-lethality](analysis/dsc3-preimplantation-lethality) |
| V.99 | Lining score and TNF response | [analysis/lining-score-response](analysis/lining-score-response) |
| V.100 | Counts posted as percentages | [analysis/counts-as-percentages](analysis/counts-as-percentages) |
| V.101 | GC content in patient lists | [analysis/gc-content-axis](analysis/gc-content-axis) |
| V.102 | HOX methylation and lifespan | [analysis/hox-methylation-lifespan](analysis/hox-methylation-lifespan) |
| V.103 | Ompenaclid trial record | [analysis/ompenaclid-record](analysis/ompenaclid-record) |
| V.104 | Berberine adenoma marker | [analysis/berberine-adenoma-marker](analysis/berberine-adenoma-marker) |
| V.105 | CLN3 lysosome folds | [analysis/cln3-lysosome-folds](analysis/cln3-lysosome-folds) |
| V.106 | Noisy tumorsphere screens | [analysis/tumoursphere-screens](analysis/tumoursphere-screens) |
| V.107 | GYPB allele and HbA1c | [analysis/gypb-hba1c](analysis/gypb-hba1c) |
<!-- bets:end -->

## Reproducing an analysis

Inputs are public datasets that are downloaded, not stored here. By default they go under `data/` in the repository;
set `BB_DATA` to put them elsewhere (see `shared/paths.py`).

```
conda env create -f environment.yml && conda activate biomedical-bets
bash analysis/<slug>/run_all.sh all        # download (cached), rerun every step, write numbers.json and figures
bash analysis/<slug>/run_all.sh figures    # numbers.json and figures only, from the committed result tables
```

Each analysis README lists its steps and inputs. Heavier steps are submitted as SLURM jobs
(`run_step.sbatch`, from the repository root); edit the partition name for your cluster, or set `BB_LOCAL=1` where
the README offers it to run them in the current shell. Set `BB_PYTHON` if `python3` is not the environment's
interpreter. Each analysis writes its headline numbers to `analysis/<slug>/numbers.json` and its figures to
`analysis/<slug>/figures/`. Figure scripts also write a copy of each figure under `site/`, which is ignored here.

## Checking a bet

```
python3 tools/check_numbers.py <slug>               # every number in the bet's text traces to numbers.json or a cited source
python3 tools/check_repro.py <slug> [--figures]     # rerun the analysis; numbers.json and figures must match exactly
python3 shared/bibcheck.py analysis/<slug>/refs.tsv # check the references against Crossref
```

`check_numbers.py` matches every number in `content/bets/<slug>.json` against `analysis/<slug>/numbers.json`, or
against `analysis/<slug>/cited_numbers.tsv`, which gives the source of each number quoted from a cited study.
`check_repro.py` keeps a copy of the current outputs under `data/repro/` before it reruns anything.

## Feedback

Each bet's page has a Feedback link that opens an issue in this repository, prefilled with the bet's number and
address (`.github/ISSUE_TEMPLATE/bet-feedback.yml`). Reports of errors, of earlier work that already makes a bet's
point, and of tests of a bet are all welcome.

## Citing

<!-- cite:start -->
Cite a bet by its track and position, for example: Biomedical Bets (2027). Bet I.1: Losing one copy of chromosome arm 3p may blunt degraders that recruit cereblon or VHL. https://bets.evodesign.org/bets/degraders-on-3p/
<!-- cite:end -->

## License

Code is released under the MIT License (`LICENSE`). Text and figures are released under CC BY 4.0
(`LICENSE-CONTENT`). The datasets and published results that the analyses download or quote remain under their own
terms.

Nothing here is medical advice.
