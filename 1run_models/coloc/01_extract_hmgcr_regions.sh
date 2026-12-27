#!/bin/bash
# Colocalization step 1 of 3: extract the HMGCR region (hg19 chr5:74,132,154-75,157,929 = HMGCR +/- 500 kb)
# (a) from the GLGC 2013 LDL cholesterol summary statistics (jointGwasMc_LDL.txt, Willer et al. 2013), and
# (b) from the UKB-PPP European discovery pQTL files of the 18 statin proteins significant by IVW (Sun et al. 2023).
# Usage: bash 01_extract_hmgcr_regions.sh <GLGC_LDL_file> <UKBPPP_pQTL_dir> <output_dir>
#   GLGC_LDL_file : jointGwasMc_LDL.txt (columns SNP_hg18 SNP_hg19 rsid A1 A2 beta se N P-value Freq.A1.1000G.EUR)
#   UKBPPP_pQTL_dir: directory holding one <PROTEIN>_<UniProt>_<OID>_v1_<Panel>.tar per protein (Synapse syn51364943, European ancestry)
#   output_dir    : where <GENE>_HMGCR_region.tsv and LDL_GLGC_HMGCR_region.tsv are written
set -euo pipefail
LDL=$1; PQ=$2; OUT=$3; mkdir -p "$OUT"
LIST="$(dirname "$0")/input_lists/statin_18_proteins_ukbppp_files.tsv"   # gene <tab> tar file name
START=74132154; END=75157929
# (a) LDL: keep header and chr5 rows inside the window (SNP_hg19 is "chr5:pos")
awk -F'\t' -v s=$START -v e=$END 'NR==1 || ($2 ~ /^chr5:/ && substr($2,6)+0>=s && substr($2,6)+0<=e)' "$LDL" > "$OUT/LDL_GLGC_HMGCR_region.tsv"
echo "LDL rows: $(($(wc -l < "$OUT/LDL_GLGC_HMGCR_region.tsv")-1))"
# (b) proteins: the chr5 discovery file inside each tar; ID column 3 is "5:pos:ref:alt:imp:v1"
while IFS=$'\t' read -r gene file; do
  m=$(tar -tf "$PQ/$file" | grep -E "discovery_chr5_")
  tar -xOf "$PQ/$file" "$m" | zcat | awk -v s=$START -v e=$END 'NR==1 || ($3 ~ /^5:/ && split($3,a,":") && a[2]>=s && a[2]<=e)' > "$OUT/${gene}_HMGCR_region.tsv"
  echo "$gene rows: $(($(wc -l < "$OUT/${gene}_HMGCR_region.tsv")-1))"
done < "$LIST"
echo DONE
