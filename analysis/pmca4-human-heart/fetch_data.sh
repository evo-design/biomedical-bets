#!/usr/bin/env bash
# Download the public inputs of pmca4-human-heart into $BB_DATA/pmca4-human-heart (default data/pmca4-human-heart).
# Run from the repository root. Existing files are kept, so a second run downloads nothing.
set -euo pipefail
A=analysis/pmca4-human-heart
D="${BB_DATA:-data}/pmca4-human-heart"
PY="${BB_PYTHON:-python3}"
UA='Mozilla/5.0 (compatible; research-data-client/1.0)'
mkdir -p "$D"/{linscheid2021,pride,gxa,uniprot,ensembl,bgee,gse204885,gse288222,gse325522}

get() {   # get <url> <out>: plain download (small or generated files); keeps an existing non-empty file
    local url="$1" out="$2"
    [[ -s "$out" ]] && return 0
    curl -sSfL --retry 5 --retry-delay 10 -m 1800 -A "$UA" -o "$out.tmp" "$url"
    mv "$out.tmp" "$out"; echo "ok $out"
}

getr() {  # getr <url> <out>: large file from a server that drops connections; resume until the server reports the end
    local url="$1" out="$2"
    if [[ -s "$out" && ! -f "$out.part" ]]; then return 0; fi
    touch "$out.part"
    for i in $(seq 1 40); do
        code=$(curl -sS -L -C - -m 1800 -A "$UA" -w '%{http_code}' -o "$out" "$url" || true)
        if [[ "$code" == "416" ]]; then rm -f "$out.part"; echo "ok $out"; return 0; fi
        sleep 3
    done
    echo "FAILED $url" >&2; exit 1
}

# 1. Linscheid et al. 2021 PLoS Biology, S1-S4 Tables, files s002-s005 (MaxQuant protein tables; human, mouse, rat, pig hearts; PXD012636)
for s in s002 s003 s004 s005; do
    get "https://journals.plos.org/plosbiology/article/file?type=supplementary&id=10.1371/journal.pbio.3001144.$s" \
        "$D/linscheid2021/pbio.3001144.$s.xlsx"
done

# 2. PRIDE processed tables of further heart proteomes (accession__file)
P=https://ftp.pride.ebi.ac.uk/pride/data/archive
while read -r acc path; do
    getr "$P/$path" "$D/pride/${acc}__$(basename "$path")"
done <<'EOF'
PXD083434 2026/09/PXD083434/YAS202505070041-1.pr_matrix.tsv
PXD043768 2025/02/PXD043768/Left_Ventricle_peptides.txt
PXD042155 2024/11/PXD042155/BH_Larance_2020_proteomic_mass_spec_data_used_in_LVvsRV.xlsx
PXD086105 2026/11/PXD086105/20250925_160512_20250925__113731__20250901_LiuV_GareS__Control_vs_HFrEF_Report.tsv
PXD074772 2026/09/PXD074772/Peptide_Report_Spectronaut.tsv
PXD074772 2026/09/PXD074772/Samples_Groups.xlsx
PXD057325 2025/06/PXD057325/report.pg_matrix.tsv
PXD057325 2025/06/PXD057325/LV_Polypharmacy_AgeSex_Metadata.xlsx
PXD054712 2025/11/PXD054712/peptides.txt
PXD061636 2025/11/PXD061636/report.pr_matrix.tsv
EOF

# 3. Expression Atlas reprocessed proteomics (condition-level tables)
for acc in E-PROT-62 E-PROT-141 E-PROT-114 E-PROT-15; do
    get "https://www.ebi.ac.uk/gxa/experiments-content/$acc/resources/ExperimentDownloadSupplier.Proteomics/tsv" "$D/gxa/$acc.tsv"
done

# 4. UniProt sequences of ATP2B1-4 (all isoforms) and MYH6/MYH7, human and mouse (for isoform-unique peptides)
U='https://rest.uniprot.org/uniprotkb/stream?format=fasta&includeIsoform=true&query='
get "${U}(gene_exact:ATP2B1+OR+gene_exact:ATP2B2+OR+gene_exact:ATP2B3+OR+gene_exact:ATP2B4)+AND+organism_id:9606+AND+reviewed:true" "$D/uniprot/atp2b_9606.fasta"
get "${U}(gene_exact:ATP2B1+OR+gene_exact:ATP2B2+OR+gene_exact:ATP2B3+OR+gene_exact:ATP2B4)+AND+organism_id:10090+AND+reviewed:true" "$D/uniprot/atp2b_10090.fasta"
get "${U}(gene_exact:Atp2b1+OR+gene_exact:Atp2b2+OR+gene_exact:Atp2b3+OR+gene_exact:Atp2b4)+AND+organism_id:10090" "$D/uniprot/atp2b_10090_trembl.fasta"
get "${U}(gene_exact:MYH6+OR+gene_exact:MYH7)+AND+organism_id:9606+AND+reviewed:true" "$D/uniprot/myh67_9606.fasta"
get "${U}(gene_exact:Myh6+OR+gene_exact:Myh7)+AND+organism_id:10090+AND+reviewed:true" "$D/uniprot/myh67_10090.fasta"

# 5. Ensembl orthologue IDs of ATP2B1, ATP2B4, MYH6, and MYH7 (to find the genes in each species' Bgee files)
for g in ATP2B1 ATP2B4 MYH6 MYH7; do
    get "https://rest.ensembl.org/homology/symbol/human/$g?type=orthologues;format=condensed;content-type=application/json" \
        "$D/ensembl/homology_$g.json"
done

# 6. Bgee v16 processed RNA-seq counts: heart libraries of 18 mammals, human included (streamed; only heart rows of the four genes kept)
if [[ ! -f "$D/bgee/DONE" ]]; then
    "$PY" $A/00_bgee_fetch.py "$D/bgee/bgee_heart_long.tsv" "$D/ensembl"
    touch "$D/bgee/DONE"
fi

# 7. GEO GSE204885 (RSEM gene results; isolated adult human ventricular cells and chamber tissue) and its sample sheet
getr https://ftp.ncbi.nlm.nih.gov/geo/series/GSE204nnn/GSE204885/suppl/GSE204885_RAW.tar "$D/gse204885/GSE204885_RAW.tar"
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE204885&targ=gsm&form=text&view=brief" "$D/gse204885/gsm_meta.txt"
if [[ ! -f "$D/gse204885/UNPACKED" ]]; then
    tar -xf "$D/gse204885/GSE204885_RAW.tar" -C "$D/gse204885" --wildcards '*genes.results.gz'
    touch "$D/gse204885/UNPACKED"
fi

# 8. GEO GSE288222 (long-read single-nucleus RNA of human left ventricle; isoform matrix and its GTF)
for f in GSE288222_matrix_isoform_all_Samples.tsv.gz GSE288222_gtf_isoform_all_Samples.gtf.gz; do
    getr "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288222/suppl/$f" "$D/gse288222/$f"
done

# 9. GEO GSE325522: bulk RNA-seq raw counts of many organs of cynomolgus macaque, dog, pig, mouse, and rat
getr https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325522/suppl/GSE325522_zoomap_rcnt_all_samples1.csv.gz \
    "$D/gse325522/GSE325522_zoomap_rcnt_all_samples1.csv.gz"

# 10. CZ CELLxGENE Census (release 2025-11-08): cardiomyocytes of human and mouse heart. This pull is run by run_all.sh
#    as a SLURM step (01_census_pull.py) and cached in $D/census/.
echo "fetch_data.sh: inputs in $D"
