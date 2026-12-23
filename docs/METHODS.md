# Methods

1. Validate sample identifiers, finite numeric expression, candidate pairs and gene availability. Provide sample-level normalized expression upstream; this tool does not normalize raw counts or estimate cell-level effects.
2. Compute Spearman correlation for each predefined pair across samples. Constant genes yield undefined correlations and are not selected. Retain edges with absolute rho at or above the specified threshold (default 0.6). The arrow follows the supplied pair orientation, not inferred direction.
3. Standardize each gene across samples using population standard deviation. Compute the unweighted mean z-score of all nonconstant predefined targets for each TF, independent of edge selection; all-constant target sets yield missing scores. Negative correlation does not reverse target-score signs.
4. Report in/out degree including isolated candidate nodes. Layout is illustrative, seeded, and does not encode genomic position.
5. Synthetic data use arbitrary gene names and fixed random seed. The generated preview is labeled synthetic. No inference, covariate adjustment, motif evidence or validation of regulatory causality is provided. Scores depend on the analyzed cohort and are not calibrated for comparisons across independent cohorts.
