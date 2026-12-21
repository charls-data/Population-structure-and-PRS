# Population structure and polygenic risk in CHARLS

Analysis and plotting code for *Fine-scale population structure and polygenic risk stratification across China from the CHARLS cohort*.

The study uses whole-genome sequencing and linked phenotypes from the China Health and Retirement Longitudinal Study (CHARLS) to investigate geographic variation in genetic ancestry, polygenic risk and rare functional variants across China.

## Find the code for a figure

| Figure | Analysis | Plotting scripts |
| --- | --- | --- |
| 1 · Genomic variation | [Variant annotation](02_variant_annotation/) and [singleton burden](04_genetic_diversity/01_singleton_burden/) | [Maps, distributions and database overlap](11_main_figures/figure_01/) |
| 2 · Population structure | [Principal components, ADMIXTURE and population differentiation](03_population_structure/) | [Population structure panels](11_main_figures/figure_02/) |
| 3 · Polygenic risk | [Score construction and evaluation](08_polygenic_risk_scores/) and [regional comparisons](10_regional_analysis/01_polygenic_scores/) | [Regional scores and hyperuricemia odds ratios](11_main_figures/figure_03/) |
| 4 · Common variants | [Heritability](05_heritability/), [GWAS](06_common_variant_gwas/) and [cross-trait analysis](07_cross_trait_analysis/) | [Heritability, association signals, gene overlap and the ABO locus](11_main_figures/figure_04/) |
| 5 · Rare variants | [Gene-based tests](09_rare_variant_analysis/) and [regional carrier frequencies](10_regional_analysis/03_carrier_rates/) | [Gene associations, burden estimates and carrier frequencies](11_main_figures/figure_05/) |

The [variant calling and recalibration](00_variant_calling/) and [genotype quality control](01_sequencing_and_qc/) modules have separate entry points. Common-variant QC starts with prepared SNP and indel panels. The upstream PLINK preparation commands are in a separate supplement. The [script index](SCRIPT_INDEX.md) lists every script, including [demographic inference](04_genetic_diversity/02_msmc2/), [supplementary plots](12_supplementary_figures/) and [source data preparation](13_source_data/).

## Using the scripts

Choose a module and read its README and the input settings in the relevant script. Numbers indicate the order of related steps within a module. Some plotting scripts also estimate statistics. For example, [Figure 3b](11_main_figures/figure_03/fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R) fits the models used for the odds ratios.

1. Prepare the required study files, reference resources and intermediate tables. Match sample identifiers and check genome builds and allele orientation before combining inputs.
2. Install the tools used by the selected scripts. The code uses Bash, R and Python 3. Major tools include GATK, bcftools, PLINK, snpEff, ADMIXTURE, MSMC2, GCTA, LDpred2, PRS-CSx and REGENIE. Package imports and command options are listed in the scripts.
3. Set paths for the local environment and run each analysis in a dedicated working directory. Some scripts replace intermediate files. Keep all participant-level inputs and outputs outside the public repository.

## Scope and data access

This repository contains research code, including reconstructed processing steps and selected supplementary analyses. Module notes describe input requirements and implementation differences that can affect estimates. The study results have not been regenerated with this release. Some figures also use external summary tables, geographic boundaries or final layout edits.

Individual-level sequencing and phenotype data are subject to controlled access. Qualified researchers can apply through the [CHARLS genetic data portal](https://charls.charlsdata.com/pages/Data/2026-charls-geneticdata/en.html) or contact the corresponding authors. The manuscript's Source Data files and Supplementary Tables report aggregate results. The repository contains scripts for preparing selected source tables and excludes participant data, reference panels and score weights.
