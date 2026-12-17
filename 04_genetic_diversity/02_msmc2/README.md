# Regional demographic history

The scripts estimate within-population and cross-population coalescence rates for four regional groups. This implementation corrects haplotype indexing and enforces complete sample blocks. The original run settings and marker panel could not be fully verified. These changes can affect the inferred trajectories.

## Input structure

The six population pairs each contain two groups of ten individuals. Each group occurs in three pair files with the same internal order. Provide pop1_ordered_samples.txt through pop4_ordered_samples.txt with one sample alias per line. Each phased, single-sample VCF contains segregating single-nucleotide variants for one autosome. File names follow `split_{sample}/{sample}_{chr}.vcf.gz`, with chr1 through chr22. The mask input is a BED of jointly callable intervals, sorted within chromosome. It must reflect callability across the samples, including invariant bases.

Use genome-wide phased data and callable intervals. Restricting the input to common GWAS markers can affect inference.

## Commands and interpretation

| Stage | Design |
| --- | --- |
| [Prepare multihetsep](01_prepare_multihetsep_by_population_pair.sh) | Select the chromosome in the callable BED and require all 20 diploid samples, with 40 haplotypes per phase resolution. |
| [Within populations](02_estimate_within_population_coalescence.sh) | Analyze the 20 haplotypes for each population, yielding 190 unordered pairs. The fourth population occupies the second block in the pop1_pop4 input. Use 40 EM iterations. |
| [Across populations](03_estimate_pairwise_cross_coalescence.sh) | Pair indices 0–19 with 20–39 for 400 comparisons per population pair. Skip sites with ambiguous phase. The script uses the default 20 iterations in MSMC2 v2.1.4. |
| [Combine rates](04_combine_cross_coalescence_rates.sh) | Supply the cross-population estimate and both within-population estimates to combineCrossCoal.py in that order. |

Check haplotype order, iteration limits, mask coverage and convergence before comparing estimates across populations.

The [demographic plot](../../12_supplementary_figures/02_population_genetics/02_plot_demographic_history.R) uses a per-generation mutation rate of 1.25 × 10⁻⁸ per base and a generation interval of 32 years. It plots 1/(2μλ) and 2λ₀₁/(λ₀₀ + λ₁₁). Region names follow the original plotting key.

See the [MSMC2 options](https://github.com/stschiff/msmc2/tree/v2.1.4), [input tutorial](https://github.com/stschiff/msmc-tools/blob/master/msmc-tutorial/guide.md) and [mask reader](https://github.com/stschiff/msmc-tools/blob/master/generate_multihetsep.py).
