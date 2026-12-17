#!/usr/bin/env bash
# Set the paths to local tools and GRCh38 resources before running.
GATK=${GATK:-gatk}                         # GATK 4.3.0.0
BCFTOOLS=${BCFTOOLS:-bcftools}             # exact historical version not established
REF=${REF:-/path/to/hg38_noalt_withrandom/hg38.fa}
RESOURCE_DIR=${RESOURCE_DIR:-$(dirname "$REF")}
HAPMAP=${HAPMAP:-$RESOURCE_DIR/hapmap_3.3.hg38_noalt_withrandom.vcf.gz}
OMNI=${OMNI:-$RESOURCE_DIR/1000G_omni2.5.hg38_noalt_withrandom.vcf.gz}
KG_SNP=${KG_SNP:-$RESOURCE_DIR/1000G_phase1.snps.high_confidence.hg38_noalt_withrandom.vcf.gz}
DBSNP=${DBSNP:-$RESOURCE_DIR/dbsnp_138.hg38_noalt_withrandom.vcf.gz}
MILLS=${MILLS:-$RESOURCE_DIR/Mills_and_1000G_gold_standard.indels.hg38_noalt_withrandom.vcf.gz}
THREADS=${THREADS:-16}
# Adjust heap sizes and thread counts for the available hardware.
HC_HEAP=${HC_HEAP:-16g}
HC_THREADS=${HC_THREADS:-1}
COMBINE_HEAP=${COMBINE_HEAP:-64g}
GENOTYPE_HEAP=${GENOTYPE_HEAP:-64g}
APPLY_HEAP=${APPLY_HEAP:-32g}
# Memory settings for the SNP and indel models.
SNP_RECAL_HEAP=${SNP_RECAL_HEAP:-64g}
INDEL_RECAL_HEAP=${INDEL_RECAL_HEAP:-24g}
