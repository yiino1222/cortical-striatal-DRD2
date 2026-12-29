# Data S2. Cortical score components and receptor comparisons

A shared cortical transcriptional state tracks DRD2 expression in human striatal projection neurons

This archive covers the module scan in Figure 3E, the component analysis in Figure S4 and the target substitutions in Figure S5A–C. The analyses reuse 40 donors from the Seattle Alzheimer’s Disease Brain Cell Atlas (SEA-AD). All hypotheses introduced in this supplement are exploratory. Tables contain aggregate estimates and gene annotations. No donor records, cell profiles or count matrices are distributed. The scatterplots display unnamed observations.

## Checks using only this archive

Extract the archive and run these commands from its root. Use Python 3.12 with NumPy, pandas and SciPy. For the plots, install Matplotlib and the Liberation Sans font.

    python check_summary.py
    python analysis/components.py --out verify
    python analysis/matched_contrasts.py analysis/archived_matches.csv
    python supp5/draw_S5.py --swap gpcr --out verify

The first command checks the 31-gene screen, M02 overlap, Figure S4 component tests, target-specific ranks and all 3,544 module–GPCR tests. It recalculates the tests from summary statistics. Resampling and the original model fits require the source data. Output SVG files in supp4 and supp5 are editable.

## Reading the tables

- analysis/input_correlations.csv gives the 4 × 4 partial correlation matrix. After covariate adjustment, S and C are standardised STR and CTX-only scores. Common = (S + C)/√2 and relative = (C − S)/√2. Positive relative values indicate higher CTX-only relative to STR.
- In analysis/component_tests.csv, r2 denotes a correlation with DRD2 in D2 SPNs and r1 a correlation with DRD1 in D1 SPNs. The signed contrast delta = r2 − r1. Fisher and Zou intervals are unadjusted. Holm correction covers four correlations and two paired contrasts separately. The holm6 columns provide an additional joint adjustment. The sample size is 40, the design rank including the intercept is nine and residual test degrees of freedom are 30.
- analysis/refit_sensitivity.csv gives the nominal two-sided P value and unadjusted 95% confidence interval for the signed difference between contrasts. Both use the same delete-one-donor jackknife standard error and a t approximation with 30 degrees of freedom (jackknife_t_lo and jackknife_t_hi). Paired percentile intervals from 50,000 donor resamples (bootstrap_lo and bootstrap_hi) and leave-one-out ranges serve as sensitivity checks. The absolute contrast is an exploratory sensitivity analysis reported with a percentile interval only. Reversing the relative axis changes signed results. The absolute contrast comparison is invariant to that choice.
- analysis/original_checks.csv compares the two scores before and after adjustment for each other. The labels panel and rest_M02 refer to STR and CTX-only. analysis/module_membership_check.csv instead changes which genes enter M02. analysis/matched_12.csv checks multiplicity across 12 archived matched-set tests. analysis/screen_verification_top31.csv lists the ranked genes.
- Figure S5A–C. gpcr/scores.csv gives the target’s rank among 443 receptors for a given score (A), the rank of its correlation among 317 target–score pairs (B) and the results under both exclusion rules (C). gpcr/focus_ranks.csv and gpcr/summary.csv provide the two example curves and the frequencies of high ranks. Use reference DRD1 and exclusions target for the primary comparison. The all443 sensitivity analysis removes all tested GPCRs from the candidate predictors. See gpcr/README.md for details.
- Figure 3E. ctxblind/scan_modules.py calculates the eight cortical module scores without the striatal screen, omitting the 443 evaluated GPCRs from the scores. The four aggregate tables under ctxblind are also present in Data S1. ctxblind/module_gpcr_scan.csv reports all 3,544 correlations. M02 retains 2,366 genes, including the 28 shared with STR. The original CTX-only score instead excludes the 28 STR genes, leaving 2,386. The q values test zero correlation. For comparisons of the M02–DRD2 correlation with other correlations see ctxblind/M02_secondary_comparisons.csv.
- targets/paired_targets.csv checks two choices of D1 comparator with paired bootstrap ranks. Rows labelled fixed_M02_minus_panel are additional sensitivity estimates obtained by removing each fitted panel from the same original M02. They do not redefine the cortical modules.
- data contains aggregate study inputs for the gene selection and scoring checks. gpcr/mapped.csv links the Human Protein Atlas annotations to the SEA-AD features. See the manuscript key resources table for data releases and citations.

## Refitting from authorised source data

Use the study-specific prepared inputs identified in STAR Methods. The original SEA-AD profiles are from the Allen Institute for Brain Science. BICAN data come from Ichihara et al. (10.5281/zenodo.24403272) and Burger et al. (10.1016/j.cell.2026.10.026). The analyses use Human Protein Atlas version 26.0 receptor annotations. Obtain the underlying data under the terms of the original providers. The following commands assume two extracted study directories. They do not download or prepare the original public releases.

Set S31 to the absolute path of Striatum31_analysis. Its base.py loads the BICAN and SEA-AD pseudobulks and covariates from its data directory. SEA.npz includes the aligned pfc, d1, d2, genes and B arrays. Set SRC to the absolute path of DRD2_RNA_ATAC_Source/data. Its SEA.csv contains donor-level residuals for the scores, individual STR genes and receptor measurements. It is distinct from the sample metadata in S31. For the module scan and target screen, the included data directory can substitute for SRC. For the donor refit and S4 scatterplots, the original SRC/SEA.csv is also required.

Run these commands in a working copy. Some scripts replace the corresponding output tables. Resampling holds BICAN gene sets and weights fixed and refits SEA-AD covariates within each draw.

    python analysis/components.py --data "$SRC" --sea "$S31/data/SEA.npz"
    python analysis/membership_check.py "$S31/data/SEA.npz" "$SRC"
    python gpcr/gpcr_control.py --analysis "$S31" --source "$SRC" --mapped gpcr/mapped.csv
    python ctxblind/scan_modules.py --sea "$S31/data/SEA.npz" --data "$SRC" --mapping gpcr/mapped.csv
    python targets/paired2.py "$S31" "$SRC" gpcr/mapped.csv
    python supp4/draw_S4.py --analysis analysis --sea "$SRC/SEA.csv" --out supp4
    python supp5/draw_S5.py --swap gpcr --out supp5

## Reading Figure 3E
For the M02 score excluding the tested GPCRs, DRD2, CMKLR2 and GABBR1 were the three positive associations at BH q < 0.05 across all 3,544 pairs. Four associations were negative at this threshold. The unadjusted P values in Figure 3E compare signed correlations with DRD2. Of 442 comparisons, 125 passed Holm correction across all comparisons. These involved 124 of 287 negative correlations and one of 155 positive correlations (OR9A2). The positive and negative counts are descriptive. The rank summaries refer to 5,000 donor resamples within the same cohort, conditional on the original gene sets and receptor panel.
