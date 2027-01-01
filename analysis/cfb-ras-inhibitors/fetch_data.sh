#!/usr/bin/env bash
# Download every public input used by analysis/cfb-ras-inhibitors (except the Tahoe-100M cell shards; see below).
#
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/cfb-ras-inhibitors/dl
# Run from the repository root. Files that already exist and are non-empty are skipped; a file downloaded here is
# checked against the SHA-256 recorded below. All inputs are open access.
#
#   bash analysis/cfb-ras-inhibitors/fetch_data.sh              # download what is missing (about 0.8 GB)
#   CHECK_ONLY=1 bash analysis/cfb-ras-inhibitors/fetch_data.sh # only check that every URL answers
#   VERIFY=1 bash analysis/cfb-ras-inhibitors/fetch_data.sh     # also re-check the hashes of files already present
#
# Tahoe-100M (tahoebio/Tahoe-100M on HuggingFace, CC0, revision 349e2a55f5538a3e73b32a06c6bdd8e9e87011e8): the four
# metadata tables are downloaded here. The 3,388 cell shards (about 320 GB) are streamed by 01_tahoe_stream.py, which
# checks each shard's size and SHA-256 against the repository listing, reduces it to pseudobulk counts, and deletes it.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cfb-ras-inhibitors/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
VERIFY="${VERIFY:-0}"
FAILED=0

check_hash() {  # check_hash FILE SHA256
  local got
  got=$(sha256sum "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then echo "SHA-256 mismatch for $1: $got (expected $2)" >&2; exit 1; fi
}

get() {  # get URL DEST SHA256
  local url="$1" dest="$2" sha="$3"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then
    if [ "$VERIFY" = "1" ]; then check_hash "$dest" "$sha"; fi
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  check_hash "$dest.part" "$sha"
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
HF=https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8
FIG=https://ndownloader.figshare.com/files

# ------------------------------------------------ Tahoe-100M metadata (Zhang et al. 2026, Cell)
get "$HF/metadata/sample_metadata.parquet" "$DL/tahoe/sample_metadata.parquet" \
    33167f0ce28cff8357c503cda67d1c7fea200bff6918ee1de3c4f3549175b9d3
get "$HF/metadata/cell_line_metadata.parquet" "$DL/tahoe/cell_line_metadata.parquet" \
    67641f5bdd3fb077978ff1fec4d0d617490674bcd42850515ae3997194c29d4d
get "$HF/metadata/drug_metadata.parquet" "$DL/tahoe/drug_metadata.parquet" \
    7a04c7a6611e74c92253163b994ff0a47191928ee7511f1c2ca508cee0e79f28
get "$HF/metadata/gene_metadata.parquet" "$DL/tahoe/gene_metadata.parquet" \
    d6104d1ca570d94832be0d27ffe8b7e4e54cfd366c9080239219f9c406eb751c

# ------------------------------------------------ GSE110397 (Ruscetti et al. 2018, Science): 8 days of trametinib or palbociclib
get "$GEO/series/GSE110nnn/GSE110397/suppl/GSE110397_PDAC_FPKM.txt.gz" "$DL/geo/GSE110397_PDAC_FPKM.txt.gz" \
    e5db9b57cc27540111e65d2741da0a285a1d8af15baf6f55609e6c5d7d6a3d53
get "$GEO/series/GSE110nnn/GSE110397/suppl/GSE110397_NSCLC_FPKM.txt.gz" "$DL/geo/GSE110397_NSCLC_FPKM.txt.gz" \
    80d744cc557500466fd295c9702d707130a6b2878145eb56f2f7f62266370b2c
get "$GEO/series/GSE110nnn/GSE110397/matrix/GSE110397-GPL16791_series_matrix.txt.gz" \
    "$DL/geo/GSE110397-GPL16791_series_matrix.txt.gz" be50eb29e0c243d80c5eec96dcb028d3153ddb923ef9473dc891cb040d2d3a9d

# ------------------------------------------------ GSE201412 (Hallin et al. 2022, Nature Medicine): MRTX1133 3 h and 24 h
get "$GEO/series/GSE201nnn/GSE201412/suppl/GSE201412_expression_read_counts.csv.gz" \
    "$DL/geo/GSE201412_expression_read_counts.csv.gz" 661f19c63f09e0cf02a4d61b33d7e8e0159fb8c3c9c3a1af412e67b1212d9fe1
get "$GEO/series/GSE201nnn/GSE201412/matrix/GSE201412_series_matrix.txt.gz" "$DL/geo/GSE201412_series_matrix.txt.gz" \
    c9e190fc338668e0764ca2c6b022e806fa815873a1a50add5886479edcba3d17

# ------------------------------------------------ GSE303051 (Bulle et al. 2026, Cancer Research): 2 weeks of KRAS inhibitor
get "$GEO/series/GSE303nnn/GSE303051/matrix/GSE303051_series_matrix.txt.gz" "$DL/gse303051/GSE303051_series_matrix.txt.gz" \
    a4d7392a3e66c10b4031dea7bf31f4e416db2ccbf35af381eda4886da1a79098
while read -r f sha; do
  gsm=${f%%_*}
  get "$GEO/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$DL/gse303051/$f" "$sha"
done <<'LIST'
GSM9116636_pa01c_vehicle_1.CAGACGATGA-GCATGCTGGA.gene_counts.txt.gz 3003e40aae0464657d6aaef6a9befca6cd36a2ffcc5e9db3a6a42e50758ee515
GSM9116637_pa01c_vehicle_2.AAGCTTCGAG-GATGTCATGC.gene_counts.txt.gz 642834bea8c2c7b5dd6fbdb363f9c9950fa9bf190b3f181bcb0400643195d35b
GSM9116638_pa01c_vehicle_3.TCGTGATCAG-ACACTACGTA.gene_counts.txt.gz 8e8499a0bf75c58370428103cbb753b5372ec693ce791cf14a2615be006b67ee
GSM9116639_pa01c_g12di_1.AGGAACAGCA-ATAACCGGCA.gene_counts.txt.gz 57732954af0f0446f439d740ec47e51946d97d1df757d0c753e916e663b46a0a
GSM9116640_pa01c_g12di_2.AGCCAAGGAC-AGGTGTCCTC.gene_counts.txt.gz c964f8ef9927a67770b9c1587019ee84c5357cb8cbda4c9344fb1a43cebd82ee
GSM9116641_pa01c_g12di_3.CGTAGATCGC-ATACGTCTCT.gene_counts.txt.gz 5c0779030986c6d0d96065befc8b76ff21041d4ac7d177a413837ecce4d25bdf
GSM9116642_Pa03c_Cont_1.LIB023696.gene_counts.txt.gz 1095d5ec36c8e572fcc6ce865efdf845e88b78d1f77db1ae0213dc394875a86a
GSM9116643_Pa03c_Cont_2.LIB023697.gene_counts.txt.gz b8bb9c6e36c4d56c1772cf1bf1a3894a3e2bd5b8208e4cf16f6f3d1f601d0f09
GSM9116644_Pa03c_Cont_3.LIB023698.gene_counts.txt.gz bfd721acd26fec3938a143b3ef035e839baed3890f24de6876149723c21798f4
GSM9116645_Pa03c_MRTX11_1.LIB023699.gene_counts.txt.gz f96bef7c63ea3af080430fd5b1be2679612d84fa0fe97047324be1d9096e7d33
GSM9116646_Pa03c_MRTX11_2.LIB023700.gene_counts.txt.gz b2a282a94e0f4b2c3b3ac01c034a4dc5e6959a7c52f6db73c9aaa5ebc26f4f05
GSM9116647_Pa03c_MRTX11_3.LIB023701.gene_counts.txt.gz 6232284b4af2752c2ffe23b4c58e42f7fcccf75618adaf3250f3874cada2f3b7
GSM9116648_Pa014c_Cont_1.LIB023702.gene_counts.txt.gz 84f336bbfd93ee384c99c8d1624a5f620d9dfe630e90a80761195ed400e597d0
GSM9116649_Pa014c_Cont_2.LIB023703.gene_counts.txt.gz 72f5046e23b6900dcce2fbe7391351fab3b16d80f5daf27ee63e21a2e54d62db
GSM9116650_Pa014c_Cont_3.LIB023704.gene_counts.txt.gz 1e81874cce03c76c728678078cbd10ca69a88f86e3f90e4a01344cbe2a340c3c
GSM9116651_Pa014c_MRTX11_1.LIB023705.gene_counts.txt.gz d9e9186812d29663e5a5becff2ac3f35de1f0315e5573e32f107c99248db2f73
GSM9116652_Pa014c_MRTX11_2.LIB023706.gene_counts.txt.gz b3879798cfae2ff8a799a3f3c742c7e0b5ce57e49d203ca59fc3086273672f10
GSM9116653_Pa014c_MRTX11_3.LIB023707.gene_counts.txt.gz 932fe3996c57a3c5d6546abf1420a4fae326ec4324ad807392ca1d405debcb6b
GSM9116654_HPAC_Cont_1.LIB023708.gene_counts.txt.gz 048f606113fcf97cad6352606782248635fecba20a43950ff634cb8cad147204
GSM9116655_HPAC_Cont_2.LIB023709.gene_counts.txt.gz 3f318b49fa6e8cfe393de239d8ebd857575acf6bc2e041bd10ac6ca0dc8c3218
GSM9116656_HPAC_Cont_3.LIB023710.gene_counts.txt.gz 1eff51bdf8477058eec028a83637b3d5c90024c4546431d8c185eab2bb670e6b
GSM9116657_HPAC_MRTX11_1.LIB023711.gene_counts.txt.gz cef29bcf13167817b5715a9f7fc2ee4b525b44aa852f70e86825931c757eeda5
GSM9116658_HPAC_MRTX11_2.LIB023712.gene_counts.txt.gz 261e241d55419217473a7a5036e332b4c595fe0e21f047c6c4ba084f15fe13b8
GSM9116659_HPAC_MRTX11_3.LIB023713.gene_counts.txt.gz d972560f70d4549540790cdc18ab947dbaeeb6e620e5e459f81755f3ab093161
GSM9116660_mia.paca_2_vehicle_1.AAGGTGTACT-GAGTCCAAGG.gene_counts.txt.gz f11754d3ec808930e2f8ae3e54273f49580aa57bb7bfaf42fa6271d7fc180dd6
GSM9116661_mia.paca_2_vehicle_2.CAGATTAGTC-CTCTACGTTA.gene_counts.txt.gz bf057d23084af4df097bae4233cbac896381c53e90c4b26abb760ce63974e046
GSM9116662_mia.paca_2_vehicle_3.AATGCACCAA-ACACGCTCCT.gene_counts.txt.gz 7f42c19ef31d7973093996d4445aac13a07072ea61c1196a4451be92f2339144
GSM9116663_mia.paca_2_g12ci_1.GTAGGAACCG-TTCCTACGAG.gene_counts.txt.gz facfd75efd223989c07fb0491e65696be853ccaf3ebef73110e1c0a483137642
GSM9116664_mia.paca_2_g12ci_2.CGCAGGAGTA-GCGACCTTGA.gene_counts.txt.gz 201c719ca132d96cda7ab811daf00cd4d499639e841a60f009784700231a8b5d
GSM9116665_mia.paca_2_g12ci_3.CACACTGTTG-ATTCCACACT.gene_counts.txt.gz 888d220a3e914a04c107c8f28605baed1e104145d99d44fdcd37efcb3da5b10c
LIST

# ------------------------------------------------ MIX-Seq (McFarland et al. 2020, Nature Communications; figshare 10298696)
get "$FIG/18716372" "$DL/mixseq/Trametinib_24hr_expt3.zip" 058439c54f5863311ae196d992b4e4375ca23c832eaf7bef54d77867c26472b8
get "$FIG/18716390" "$DL/mixseq/DMSO_24hr_expt3.zip" 1efb688c8b1c1633f0947ae42e4ac8df6a4b5faec5e596e9e9effd1fcb134c4e
get "$FIG/18716363" "$DL/mixseq/Dabrafenib_24hr_expt3.zip" ae569610fcd3537e715bda2d460c15928e43a1742356b60b233d237dccefd274
get "$FIG/18716339" "$DL/mixseq/Trametinib_24hr_expt1.zip" 0a8e5cbdc3772fe6a35b6298f1a8e9a005a9bfe03b07a9987912f608f86a0a5c
get "$FIG/18716354" "$DL/mixseq/DMSO_24hr_expt1.zip" be84ad6bd1ce4b7291e1842d2b9294c9d272f8b61e857cd2345fb21745bcacb8
get "$FIG/24848534" "$DL/mixseq/Trametinib_expt10.zip" 6b57c269f9d6ffd4d528289096bfff66e889a757b70375c30518e952410e1604
get "$FIG/24848513" "$DL/mixseq/DMSO_expt10.zip" c5c956cb88c0aadb805cc2b60835860efeb7a4e2cbefe0b2a53b72f9d9b0185b

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs present in $DL"
