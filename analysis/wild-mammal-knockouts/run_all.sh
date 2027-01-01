#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/run_all.sh all       # downloads (cached), every part's compute steps,
#                                                           # numbers.json, and figures
#   bash analysis/wild-mammal-knockouts/run_all.sh figures   # numbers.json and figures from the existing results/
#   bash analysis/wild-mammal-knockouts/run_all.sh compute   # the compute steps of every part only (used by "all")
#
# The analysis has fourteen parts, one folder each (see README.md). In "all", each part's results/ and figures/ are
# deleted, its inputs are fetched (cached files are kept), and its compute steps run in order. Outside SLURM, "all"
# submits the compute steps as one job (compute.sbatch, 16 CPUs, 96 GB, a few hours) with sbatch --wait; inside a
# SLURM job they run directly. "figures" re-runs each part's numbers and figure scripts, merges the parts' numbers into
# numbers.json, draws the overview figure (fig1), and copies the fourteen part figures as fig2 to fig15, in page order;
# all fifteen PNGs are also copied to site/assets/figures/wild-mammal-knockouts/.
#
# Interpreter and tools: BB_PYTHON (default python3, resolved before BB_TOOLS goes on PATH; needs pandas, pyarrow,
# requests, biopython, pysam, and matplotlib); BB_TOOLS, a folder holding miniprot 0.18, minimap2 2.2x, BLAST+ 2.x,
# samtools, and tabix (default: the "rtl" conda environment if conda is available, otherwise whatever is on PATH). A
# first download of the read-level inputs of apoc3_camelids, cxcl11_canids, and abcg8_seals also needs the SRA Toolkit
# (SRA_BIN) and zstd (see those parts' fetch_data.sh).
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts
export BB_PYTHON="${BB_PYTHON:-$(command -v python3)}"
PY="$BB_PYTHON"
if [ -z "${BB_TOOLS:-}" ] && command -v conda > /dev/null; then BB_TOOLS="$(conda info --base)/envs/rtl/bin"; fi
if [ -n "${BB_TOOLS:-}" ] && [ -d "$BB_TOOLS" ]; then export PATH="$BB_TOOLS:$PATH"; export BB_TOOLS; fi
mkdir -p data/logs "${BB_DATA:-data}/logs" $A/results $A/figures

# page order, which is also the order of the part figures (fig2 to fig15)
PARTS="f11_bats angptl3_rousettes apoc3_leafnosed apoc3_camelids npc1l1_rhinos abcg8_seals map3k15_camelids
nlrp3_molossids alkal1_bats cxcl11_canids htra4_placentals ubd_spiny folr2_spiny tnni3k_spiny"

compute_part() {  # the "all" branch of each part's own run_all.sh, with SLURM steps run directly
  local p="$1" P="$A/$1"
  echo "== $p compute $(date +%T)"
  rm -rf "${P:?}/results" "${P:?}/figures" "${P:?}/numbers.json"
  mkdir -p "$P/results" "$P/figures"
  case "$p" in
    f11_bats|angptl3_rousettes)
      bash $P/fetch_data.sh
      bash $P/03_compute.sbatch ;;
    apoc3_leafnosed)
      bash $P/fetch_data.sh
      bash $P/03_compute.sbatch
      $PY $P/04_refseq.py > /dev/null ;;
    npc1l1_rhinos|map3k15_camelids)
      bash $P/fetch_data.sh
      $PY $P/01_toga.py > /dev/null
      $PY $P/02_miniprot.py > /dev/null
      $PY $P/03_burden.py > /dev/null
      $PY $P/03b_refseq.py > /dev/null ;;
    nlrp3_molossids)
      $PY $P/00a_locate_loci.py check
      bash $P/fetch_data.sh
      $PY $P/01_toga.py > /dev/null
      $PY $P/02_miniprot.py > /dev/null
      $PY $P/03_burden.py > /dev/null ;;
    alkal1_bats|htra4_placentals)
      bash $P/fetch_data.sh
      bash $P/compute.sbatch ;;
    ubd_spiny)
      bash $P/fetch_data.sh
      bash $P/01_search.sbatch
      (cd $P && $PY 02_locus.py && $PY 03_proteins.py) ;;
    folr2_spiny)
      bash $P/fetch_data.sh
      bash $P/01_miniprot.sbatch
      (cd $P && $PY 02_lesions.py && $PY 03_toga.py && $PY 04_refseq.py) ;;
    tnni3k_spiny)
      bash $P/fetch_data.sh
      bash $P/01_search.sh
      $PY $P/02_compare.py
      $PY $P/02_nucleotide.py
      $PY $P/02_toga.py ;;
    apoc3_camelids)
      bash $P/fetch_data.sh
      bash $P/run_step.sbatch 01_toga.py 02_genomes.py 03_rnaseq.py 04_refseq.py ;;
    cxcl11_canids)
      bash $P/fetch_data.sh
      bash $P/run_step.sbatch 01_lesions.py 02_dog10k.py 03_rna.py
      # the small reference sequences and annotation records that 04_numbers.py reads, kept in results/
      local D="${BB_DATA:-data}/wild-mammal-knockouts/cxcl11_canids"
      mkdir -p $P/results/inputs/annot $P/results/inputs/ref
      cp "$D"/annot/uniprot_O14625.json "$D"/annot/ensembl_lookup_ENSCAFT00845052923.json \
         "$D"/annot/ensembl_genomic_ENSCAFT00845052923.txt "$D"/annot/ensembl_homology_human.json \
         "$D"/annot/refseq_XP_091293922.gp "$D"/annot/refseq_XP_025848815.gp $P/results/inputs/annot/
      cp "$D"/ref/human_CXCL11_cds.fna "$D"/ref/cat_CXCL11_cds.fna $P/results/inputs/ref/ ;;
    abcg8_seals)
      bash $P/fetch_data.sh
      bash $P/run_step.sbatch 01_windows.py 02_toga.py 03_refseq.py 04_liver.py 05_rawreads.py ;;
  esac
}

numbers_part() {  # each part's numbers.json and its own figure (kept in the part folder)
  local p="$1" P="$A/$1"
  mkdir -p "$P/figures"
  case "$p" in
    f11_bats|angptl3_rousettes|apoc3_leafnosed)
      $PY $P/05_numbers.py > /dev/null
      $PY $P/06_fig1.py > /dev/null ;;
    npc1l1_rhinos|map3k15_camelids|nlrp3_molossids)
      $PY $P/04_numbers.py > /dev/null
      $PY $P/05_fig1.py > /dev/null ;;
    alkal1_bats|htra4_placentals|ubd_spiny|folr2_spiny)
      (cd $P && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py > /dev/null) ;;
    tnni3k_spiny)
      $PY $P/03_numbers.py > /dev/null
      $PY $P/04_figure.py > /dev/null ;;
    apoc3_camelids)
      $PY $P/05_numbers.py > /dev/null
      $PY $P/06_fig1.py > /dev/null ;;
    cxcl11_canids)
      $PY $P/04_numbers.py > /dev/null
      $PY $P/05_fig1.py > /dev/null ;;
    abcg8_seals)
      $PY $P/06_numbers.py > /dev/null
      $PY $P/07_fig1.py > /dev/null ;;
  esac
}

case "$stage" in
  compute)
    # The parts' SLURM scripts, run here with bash, cd to $SLURM_SUBMIT_DIR. Point it at this checkout, so that a caller
    # that is itself a SLURM job submitted from another folder does not send the parts' outputs there.
    export SLURM_SUBMIT_DIR="$PWD"
    for p in $PARTS; do compute_part "$p"; done
    echo "compute: done $(date +%T)"
    exit 0 ;;
  all)
    if [ -n "${SLURM_JOB_ID:-}" ]; then
      bash $A/run_all.sh compute
    else
      sbatch --wait $A/compute.sbatch > /dev/null
    fi ;;
  figures) ;;
  *) echo "usage: $0 [all|figures|compute]" >&2; exit 2 ;;
esac
for p in $PARTS; do numbers_part "$p"; done
$PY $A/01_overview.py > /dev/null
$PY $A/02_numbers.py > /dev/null
$PY $A/03_fig1.py > /dev/null
$PY $A/04_part_figures.py > /dev/null
echo "run_all.sh $stage: done $(date +%T)"
