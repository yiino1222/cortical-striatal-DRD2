# Target substitution in the STR analysis

Run with Python, NumPy, pandas and SciPy. The original extracted directories are required for recomputation.

    python gpcr_control.py --analysis /path/to/Striatum31_analysis --source /path/to/DRD2_RNA_ATAC_Source/data

The reference is DRD1 in D1 SPNs. Of 443 GPCRs in the original SEA-AD comparison, 425 mapped to the BICAN analysis gene universe and 317 were detected in at least 80% of D2 SPN pseudobulks in each of three BICAN striatal regions. In turn, each of these 317 served as the D2 SPN transcript during gene selection. The search required a positive D2 minus D1 correlation difference in every region. The 31 genes with smallest maximum regional two-sided Dunn–Clark P were selected, with ties resolved by gene symbol. For each target, BICAN caudate PC1 weights were learned from the standardised sums of D1 and D2 standardised residuals. The sign was set to yield a positive sum of coefficients. The weights were applied to frontal L2/3 IT residuals in 40 SEA-AD donors. All scores were ranked against the same 443 caudate D2 SPN GPCR transcripts by signed correlation. Original DRD2 panel membership, PC1 weights and all 443 correlations were reproduced before reporting. The script uses base.py and files in data/ from Striatum31_analysis.

- target excludes the designated target, DRD1–DRD5 and the designated D1 comparator from predictors.
- all443 additionally excludes the entire set of 443 evaluated GPCRs as predictors. This avoids giving any panel a different candidate gene universe in the main DRD1 reference analysis.
- ADORA2A with ADORA1 as the D1 comparator is reported separately as an alternative design. It is excluded from all pooled summaries.
- mapping_443.csv is the relevant subset of DRD2_Receptor_Specificity/mapped.csv. target_eligibility.csv contains the original fixed-score correlations and detection fractions. scores.csv gives one row per trained score, panels.csv contains its genes and weights, and focus_ranks.csv reports every test GPCR for DRD2 and ADORA2A panels.
- target_rank in scores.csv asks where the selected GPCR ranks among the 443 genes evaluated using that single score. rank_self_r_across_targets instead ranks the 317 correlations obtained by pairing each selected GPCR with its own score, in descending order. summary.csv describes the 317 targets, the 316 alternatives to DRD2 and the eight targets with median D2 SPN CPM from 0.5 to 2 times that of DRD2.

These frequencies are descriptive. Scores share training data, evaluation donors and sometimes many genes. Target genes differ in abundance and coexpression. The frequency of first ranks is not a permutation P value or a probability under a null hypothesis. This screen concerns STR only. It does not independently select or evaluate CTX-only modules. No donor-level data are included.
