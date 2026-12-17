# Cross-trait analysis

The workbook identifiers S3–S6 correspond by topic to Supplementary Tables 7–10 (phenotype summary, lead associations, shared loci and shared genes). The script checks the row counts against the study totals without filtering results to match them.

For Figure 4c, the heatmap uses the full candidate gene sets to compute Jaccard indices. A cell is displayed only when at least one shared gene has a mapped variant with P < 5 × 10⁻⁸ in either phenotype. A blank cell can therefore have nonzero overlap. The module links use genes mapped to supported, LD-clumped genome-wide significant lead variants.

Shared loci and genes, anchored gene overlap and module enrichment. The ABO locus analysis is part of the Figure 4d script.

- [01_compile_lead_associations_and_shared_loci.R](01_compile_lead_associations_and_shared_loci.R)
- [02_compute_cross_trait_gene_overlap_and_modules.R](02_compute_cross_trait_gene_overlap_and_modules.R)

[Return to the study overview](../README.md)
