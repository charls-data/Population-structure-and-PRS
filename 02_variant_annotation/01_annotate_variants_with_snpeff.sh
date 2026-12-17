#!/usr/bin/env bash
# Annotate variants with SnpEff

java -jar tools/snpEff.jar eff -v GRCh38.99 analysis_variants.vcf.gz > anno.vcf
