# Short-variant discovery and recalibration

This module starts from indexed BAM files aligned to GRCh38 (hg38_noalt_withrandom) after duplicate marking and base quality score recalibration. It covers single-sample calling, chromosome-level joint genotyping and variant quality score recalibration (VQSR).

## Inputs and software

Use Bash 4 or later, GATK 4.3.0.0, bcftools and R for the diagnostic plots. Set the paths in [config.sh](config.sh) or supply environment variables. The reference FASTA, index, sequence dictionary and indexed training VCFs must agree on assembly and contig names. Use one sample per gVCF and a consistent sample order across joint VCFs.

## Running the workflow

Run the examples from this directory. The commands illustrate one autosome. Repeat calling for each sample and joint genotyping for each chromosome. Assemble the complete ordered list of nonoverlapping joint VCFs before fitting the cohort-wide models. Check memory and file descriptor limits before scaling up.

```bash
# 1. Repeat for each participant. Optional third argument restricts an interval.
bash 01_haplotypecaller.sh /data/sample001.bqsr.bam /data/gvcf/sample001.g.vcf.gz

# 2. Repeat for each chromosome. gvcf_paths.txt contains all sample gVCF paths,
# one per line, with the same cohort for each chromosome. No sample batching.
bash 02_joint_genotyping.sh gvcf_paths.txt chr17 joint

# 3. ordered_joint_vcf_paths.txt lists all joint-called shards in reference order,
# e.g. joint/joint.chr1.vcf.gz, joint/joint.chr2.vcf.gz, etc. (one per line).
bash 03_prepare_sitesonly.sh ordered_joint_vcf_paths.txt QC

# 4. Fit one SNP model and one indel model using the full sites-only VCF.
# SNP and INDEL can be submitted independently instead of ALL.
bash 04_variant_recalibrator.sh QC ALL

# 5. Apply the same cohort-wide models to each genotype-bearing joint VCF shard.
bash 05_apply_vqsr.sh joint/joint.chr17.vcf.gz chr17 QC vqsr

# 6. Produce separate full PASS and SNP-only input VCFs.
bash 06_prepare_analysis_vcf.sh vqsr/VQSR.chr17.vcf.gz results/chr17

```

## Recalibration parameters

| Model | Annotations | Resources (prior) | Truth sensitivity |
|---|---|---|---|
| SNP | QD, FS, MQ, SOR, DP, MQRankSum, ReadPosRankSum | HapMap 3.3 (15), Omni 2.5 (12), 1000G phase 1 high-confidence SNPs (10), dbSNP 138 (2) | 99.5% |
| INDEL | FS, QD, SOR, DP, ReadPosRankSum, MQRankSum | Mills and 1000G gold-standard indels (12), dbSNP 138 (2) | 99.0% |

The model-fitting scripts use the same tranche grid for both variant classes. Fit the models on the sites-only VCF. Apply them to joint VCFs containing genotypes, first for indels and then for SNPs.

## Output files

| File | Contents and use |
| --- | --- |
| `vqsr/VQSR.<interval>.vcf.gz` | Recalibrated records with FILTER labels. |
| `results/<interval>.PASS.vcf.gz` | Passing records including SNVs and indels, with site and genotype annotations. Use this branch for the variant catalog and rare-variant analyses. Recalculate allele counts after sample selection. |
| `results/<interval>.biallelic_snps.PASS.GT.vcf.gz` | Normalized biallelic SNPs with genotype calls only. Sites without called genotypes are removed. Monomorphic records may remain. |

## Implementation scope

The VQSR resources, priors, thresholds and application order follow the study commands and VCF headers. Steps 01–03 and 06 reconstruct the workflow. The exact calling intervals, sex chromosome settings, bcftools version and treatment of unfiltered records could not be verified for the original run. This implementation selects PASS records and applies no additional site filters or genotype quality mask. Genotype quality masking in the original run remains unconfirmed. Memory and thread defaults can be adjusted for the computing environment.

See [genotype quality control](../01_sequencing_and_qc/) for sample and marker filtering.
