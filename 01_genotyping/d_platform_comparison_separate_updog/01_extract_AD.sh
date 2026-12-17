#!/bin/bash
# 01_extract_AD.sh -- pull biallelic SNPs and allele depths (AD) out of each raw VCF.
# Usage:  bash 01_extract_AD.sh [capture.vcf] [flex.vcf]
# Output per platform: <name>.AD.tsv  (CHROM POS REF ALT, then one "ref,alt" AD column per sample)
# Uses bcftools when it is installed; otherwise falls back to awk (AHPCC has no bcftools module).
# Sample deletions and renaming happen in 02_updog.R.
set -euo pipefail
CAPTURE_VCF=${1:-ARK_133903_SNPs_Raw.vcf}                    # CaptureSeq raw VCF
FLEX_VCF=${2:-MAF0.2_DP10_Corrected_ARK_133905_SNPs.vcf}     # FlexSeq VCF (alleles + depth only; UpDog already run)
module load bcftools 2>/dev/null || true

extract () {   # $1 = vcf, $2 = output file
  if command -v bcftools >/dev/null 2>&1; then
    bcftools view -m2 -M2 -v snps "$1" -Ou | bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$2"
  else
    # awk: single-base REF and ALT, one ALT allele only; AD located by name in the FORMAT field
    { case "$1" in *.gz) zcat "$1";; *) cat "$1";; esac; } | awk -F'\t' -v OFS='\t' '
      /^##/ { next }
      /^#CHROM/ { printf "CHROM\tPOS\tREF\tALT"; for (i = 10; i <= NF; i++) printf "\t%s", $i; print ""; next }
      length($4) == 1 && length($5) == 1 && $5 ~ /^[ACGT]$/ {
        n = split($9, f, ":"); a = 0; for (k = 1; k <= n; k++) if (f[k] == "AD") a = k
        printf "%s\t%s\t%s\t%s", $1, $2, $4, $5
        for (i = 10; i <= NF; i++) { split($i, g, ":"); printf "\t%s", (a && (a in g)) ? g[a] : "." }
        print "" }' > "$2"
  fi
  echo "$2: $(($(wc -l < "$2") - 1)) biallelic SNPs, $(($(head -1 "$2" | awk -F'\t' '{print NF}') - 4)) samples"
}
extract "$CAPTURE_VCF" captureseq.AD.tsv
extract "$FLEX_VCF"    flexseq_alleles_AD.tsv
