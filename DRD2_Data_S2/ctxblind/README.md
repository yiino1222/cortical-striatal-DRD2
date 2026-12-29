# Frontal cortical modules and caudate GPCR expression

This exploratory sensitivity analysis uses the eight existing BICAN modules. Their membership was previously defined using frontal cortical L2/3 IT expression only. No ranking or weights from the striatal gene screen enter any of the eight scores. The module definitions remain fixed. The comparison panel is the same 443 GPCRs used in Figure 3. As in that figure, eligible receptors exclude members of the earlier and current STR panels and require detection in at least 80% of SEA-AD D2 SPN profiles. The analysis retains this historical panel for comparability. It does not constitute an independent replication or a completely prespecified discovery exercise.

## Reproduction

Use Python with NumPy, pandas and SciPy (with scipy.stats.false_discovery_control). Unzip the three study archives and adjust the arguments to their actual paths. Run the following command in the folder containing scan_modules.py.

    python scan_modules.py --sea ../Striatum31_analysis/data/SEA.npz --data ../DRD2_RNA_ATAC_Source/data --mapping ../DRD2_Receptor_Specificity/mapped.csv --out results

Use only the authorised study files. The script produces aggregate tables. The SEA-AD single-nucleus RNA data are from the Allen Institute for Brain Science. The cortical modules use BICAN data from Ichihara et al., doi 10.5281/zenodo.24403272 and Burger et al., doi 10.1016/j.cell.2026.10.026. Receptor annotations are from Human Protein Atlas v26.0 as mapped for Figure 3.

## Methods

For each of eight cortical modules I removed any of the 443 tested GPCRs by its matching gene identifier before computing expression scores. This removes possible contributions by the same measured genes in the cortex and caudate. It does not change the original BICAN clustering. Each cortical score averages the remaining cortical log2(1 + CPM) values after dividing by the corresponding BICAN residual standard deviations determined before clipping. The GPCR-excluded M02 score retains 2,366 of 2,414 genes. It differs from the 2,386-gene CTX-only score because it excludes the 48 measured GPCRs within M02 and retains the 28 STR members. No striatal target is used to select modules or fit their weights. For a separate consistency check I reproduced all 443 published CTX-only correlations using the original definition to within 5.0 × 10^−11.

I regressed each score and each caudate D2 SPN transcript on the original SEA-AD design for 40 matched donors, including an intercept, age, sex, postmortem interval, Alzheimer’s disease neuropathologic change, frontal RNA integrity and three measures of sequencing depth (frontal L2/3 IT, caudate D1 and caudate D2). The design has rank nine. Signed partial Pearson correlations use 30 residual degrees of freedom in two-sided t tests. The Benjamini–Hochberg procedure covers all 3,544 zero-correlation tests together. The corresponding Bonferroni adjustment is also reported. Fisher intervals are unadjusted 95% intervals.

- module_overview.csv reports sizes, leading positive associations and DRD2 and ADORA2A results for each module.
- module_gpcr_scan.csv reports all 3,544 associations and signed ranks. The two-sided P and BH q values test zero correlation. They do not test rank or superiority to other GPCRs.
- M02_secondary_comparisons.csv reports exploratory paired differences within M02. I subtracted each comparator’s correlation from the DRD2 correlation, applied two-sided Dunn–Clark tests and computed Zou 95% intervals using effective n = 32. Holm adjustment covers these 442 comparisons. Pairwise inference is conditional on M02 and DRD2, with no allowance for the historical selection of that pair.
- M02_secondary_ranks.csv reports 5,000 paired bootstrap samples (seed 20261229) and leave-one-out ranks for the fixed GPCR-excluded M02 score. I refitted the covariate models after each resampling while holding module composition, scale factors and the GPCR list fixed. The reported frequencies describe sampling stability.

## Interpretation
For the M02 score excluding the tested GPCRs, DRD2, CMKLR2 and GABBR1 were the three positive associations at BH q < 0.05 across all 3,544 pairs. Four associations were negative at this threshold. The unadjusted P values in Figure 3E compare signed correlations with DRD2. Of 442 comparisons, 125 passed Holm correction across all comparisons. These involved 124 of 287 negative correlations and one of 155 positive correlations (OR9A2). The positive and negative counts are descriptive. The rank summaries refer to 5,000 donor resamples within the same cohort, conditional on the original gene sets and receptor panel.

The M02–DRD2 correlation ranks first within M02 and eleventh across all pairs. Its BH q value is 0.00627 and its Bonferroni-adjusted P value is 0.0815. Neither value tests the difference from other GPCRs. The comparisons with CMKLR2 and GABBR1 do not establish a difference in magnitude or equivalence.
