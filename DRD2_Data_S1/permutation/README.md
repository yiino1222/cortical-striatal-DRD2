# Donor-permutation sensitivity analysis for gene-set overlap

Run with Python 3, NumPy, pandas, and SciPy.

```
python permutation.py /path/to/Striatum31_analysis/data
python permutation.py /path/to/Striatum31_analysis/data --extra bank --outdir bank
```

The original BICAN pseudobulk inputs are required to regenerate the statistics. Only the gene names in SEA.npz are used for alignment. No SEA-AD expression values enter the permutation test. No individual-level observations are exported.

## Which null is tested?

This analysis asks whether a striatal screen would identify 31 genes this concentrated in a cortical module if the association of the paired receptor measurements with the striatal gene-expression profiles were broken by donor shuffling. Covariate-adjusted transcriptional profiles, within-tissue gene dependence, fixed cortical module assignments and assay availability are preserved. The null is conditional on the expression measurements and the existing modules. It is distinct from sampling 31 exchangeable genes by a hypergeometric model, and from the separate matched-gene test of the association between cortical scores and caudate DRD2.

## Procedure

1. Rebuild the original BICAN residualization and donor matching for caudate head, putamen and nucleus accumbens. The screen considers the original 15,277 genes. Fit the nuisance regression in each region to the paired receptor RNA measurements (DRD2 in D2 SPNs, DRD1 in D1 SPNs).
2. Permute both receptor residuals together across donors within the seven observed region-availability strata of sizes 13, 2, 40, 2, 13, 2 and 68. The same donor mapping is applied to all regions. This preserves joint donor identity across the two measurements and all available regions. Reproject the permuted residuals off the original region-specific nuisance design, equivalent to adding them to nuisance fitted values and refitting that design. A second sensitivity run also stratifies by brain bank.
3. In each draw recompute the paired two-sided Dunn–Clark contrasts. Retain genes with a larger D2 than D1 correlation in all three regions. Rank by ascending maximum regional P, equivalent to descending minimum signed Z among genes with a positive difference in all regions. Reselect the top 31. Check that the unpermuted screen reproduces the 6,378 directionally eligible genes, selected genes, edge P value and 28-gene overlap.
4. Count hits of each selected panel in the eight cortical modules, using the maximum count across modules to account for examining all eight. The empirical one-sided P is (1 + number of shuffles meeting or exceeding the observed statistic) / 10,000, using 9,999 draws. This is approximate because exchangeability of residuals within strata is an assumption, especially in small strata. No correction is made for retrospectively choosing a panel size or analysis plan.
5. The original screen is repeated exactly and is also compared with an analysis restricted to 11,592 genes eligible for both workflows, including seven unassigned genes. All 31 observed hits are eligible in both screens. In each null panel selected from the original 15,277, genes outside the cortical universe count as no hits. The joint screen reranks after restriction and always selects 31 shared-eligible genes. M02 contains 2,396 of those 11,592 genes.

## Outputs

- donor_permutation.csv reports the observed number of genes in M02, maximum count over eight modules, and the maximum negative log10 hypergeometric tail over the modules as an optional size-adjusted statistic. The corresponding P values for all three statistics are empirical permutation estimates. The latter compares each module to its own expected abundance, while the maximum raw count does not.
- original_overlap_draws.csv.gz and joint_overlap_draws.csv.gz give the eight counts in every draw. Row 0 is the observed panel.
- observed_STR_selection.csv lists the unpermuted top 31 genes and module memberships.
- bank/ contains the rerun stratified by region availability and brain bank.

## Numerical check

The high concentration of coexpressed markers under this null illustrates why a simple random-gene calculation can be optimistic. Under joint eligibility, 6.41 of 31 genes would fall into M02 on average under exchangeable-gene sampling, whereas the mean under donor permutation and gene reselection was 10.60 for M02 and 14.57 for the largest overlap across modules. The observed counts across M01 to M08 were 0, 28, 1, 0, 2, 0, 0, and 0, respectively.

| Reselection universe | Blocking beyond regional sampling | Overlap ≥28 in any module | Empirical P |
|---|---|---:|---:|
| 11,592 eligible for both workflows | None | 30/9,999 | 0.0031 |
| 11,592 eligible for both workflows | Brain bank | 37/9,999 | 0.0038 |
| 15,277 eligible for striatal screening | None | 6/9,999 | 0.0007 |
| 15,277 eligible for striatal screening | Brain bank | 5/9,999 | 0.0006 |

These results do not establish validation in an independent cohort. The cortical module was defined independently of striatal RNA labels but uses BICAN donors shared with the striatal analysis.
