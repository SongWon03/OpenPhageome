#!/usr/bin/env bash
# step1_download.sh -- STEP 1 원본 받기. 소스 하나씩: bash step1_download.sh <source> <받을 폴더>
# 받은 뒤에는 step1_snapshot.py로 raw/<source>/에 고정한다 (Makefile의 snapshot-* 타깃).
# [수동]이라고 적힌 단계는 웹 화면에서 직접 받아야 하는 것. 2026-11 수집 때 쓴 방법을 그대로 적음.
set -euo pipefail
SRC=${1:?source: ncbi | ncbi_taxonomy | opengenome2 | mgv | gpd | phagescope}
DIR=${2:?download dir}
mkdir -p "$DIR" && cd "$DIR"

case "$SRC" in
ncbi)
  # [수동] NCBI Virus 웹에서 아래 11개 분류군을 각각 검색 → Nucleotide completeness = complete
  #        → metadata CSV 내려받기 (Accession 포함). 파일명: <분류군>_<건수>_sequences.csv
  #   main   : Caudoviricetes, Microviricetes, Bacteriophage sp., Faserviricetes, Tectiliviricetes,
  #            Belvinaviricetes, Obscuriviridae, Ainoaviricetes, Plasmaviridae
  #   add_rna: Leviviricetes, Matsushitaviridae
  for b in main add_rna; do
    [ -d "$b" ] || { echo "[수동] $DIR/$b/ 에 CSV를 먼저 넣으세요"; exit 1; }
    tail -q -n +2 "$b"/*_sequences.csv | cut -d, -f1 | sort -u > "$b/merged_acc.txt"
  done
  datasets download virus genome accession --inputfile main/merged_acc.txt    --filename main/ncbi_virus_phage_complete.zip
  datasets download virus genome accession --inputfile add_rna/merged_acc.txt --filename add_rna/add.zip
  ;;
ncbi_taxonomy)
  # 서열 zip과 같은 날짜판. DATE=YYYY-MM-01
  DATE=${DATE:?DATE=YYYY-MM-01 (서열을 받은 달의 1일)}
  wget -q "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_${DATE}.zip"
  unzip -q "taxdmp_${DATE}.zip" nodes.dmp names.dmp merged.dmp delnodes.dmp
  ;;
opengenome2)
  # 서열: HF arcinstitute/opengenome2  fasta/plasmids_phage/imgvr.fasta.gz
  huggingface-cli download arcinstitute/opengenome2 fasta/plasmids_phage/imgvr.fasta.gz \
      --repo-type dataset --local-dir .
  # [수동] metadata: MetaVR(https://meta-virome.org) Downloads 페이지의 uvig.tsv
  [ -f uvig.tsv ] || echo "[수동] $DIR/uvig.tsv 를 MetaVR에서 받아 넣으세요"
  ;;
mgv)
  # MGV v1.0 (2021-07-08). URL은 2026-11 수집 기준, 바뀌었으면 포털에서 확인
  B=https://portal.nersc.gov/MGV/MGV_v1.0_2021_07_08
  for f in mgv_contigs.fna mgv_contig_info.tsv mgv_host_assignments.tsv README.txt; do wget -q "$B/$f"; done
  ;;
gpd)
  # GPD (Camarillo-Guerrero 2021). URL은 확인 필요
  B=https://ftp.ebi.ac.uk/pub/databases/metagenomics/genome_sets/gut_phage_database
  for f in GPD_sequences.fa.gz GPD_metadata.tsv README.txt; do wget -q "$B/$f"; done
  ;;
phagescope)
  # [수동] PhageScope Download 페이지: all_phage_meta_data_v2.tsv + 소스별 fasta 18개
  #   BAPS CHVD ELGV GOV2 GSV GVD HPGC IGVD OPD OVD PhagesDB STV SVD TemPhD TYMEFLIES_Viral UHGV URPC VMGC
  echo "[수동] $DIR 에 PhageScope 파일을 받아 넣으세요"
  ;;
*) echo "unknown source: $SRC"; exit 1 ;;
esac
ls -l
