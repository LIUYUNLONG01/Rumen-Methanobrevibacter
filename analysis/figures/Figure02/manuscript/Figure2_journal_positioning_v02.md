# Figure 2 positioning for Microbiome / ISME Journal-level review

Figure 2 is designed as the manuscript’s pangenome evidence layer rather than a descriptive gene-count figure. Its review-facing logic is:

1. **Control redundancy before biological inference.** Prevalence and openness are evaluated at the ANI-cluster level rather than by treating all 447 genomes as independent observations.
2. **Expose assembly-quality dependence.** The completeness–richness relationship is shown in the main figure because it directly determines how “core” and “absence” can be interpreted in MAG-rich datasets.
3. **Separate robust inference from sensitivity.** Tier B is the preferred persistent set; Tier A is conservative and Tier C is explicitly model-dependent. The manuscript does not relabel Tier C as a definitive core.
4. **Control phylogenetic structure in MCR-state comparisons.** Raw enrichment alone is insufficient. Candidate modules require tree-aware and matched-neighbour support.
5. **Do not convert suggestive q values into significance claims.** The minimum non-MCR phylogenetic-bootstrap q is approximately 0.069, and no non-MCR family reaches q < 0.05. The figure therefore uses “candidate module” and “association”, not “determinant”, “dependency” or “coevolution”.
6. **Use physical linkage as an orthogonal line of evidence.** OG0002535 is highlighted because it combines MCRII enrichment with repeated local linkage, while the stronger mechanistic hypotheses are reserved for subsequent structural and experimental analyses.

This positioning supports a coherent transition from Figure 1 (phylogeny and MCR-state distribution) to Figure 2 (quality-aware pangenome and MCRII-associated gene content), followed later by locus architecture, structural diversity and compound–MCR interaction analyses.
