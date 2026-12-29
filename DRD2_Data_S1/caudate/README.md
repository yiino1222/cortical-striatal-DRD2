# Figures 2G and 4. Caudate RNA and receptor-proximal accessibility

## Figure legend

(Figure 2G) In 40 SEA-AD donors with paired frontal and caudate samples, the STR score in frontal layer 2/3 intratelencephalic neurons covaried with the shared caudate STR score. To obtain the shared score, I added the separately standardised D1 and D2 spiny projection neuron (SPN) residuals for each gene, restandardised each sum, then applied fixed weights. The right panel relates the local D2 SPN score to DRD2 RNA in those cells. SEA-AD covariates included age, sex, postmortem interval, Alzheimer’s pathology, cortical RNA integrity and sequencing depth in all three populations.

(Figure 4A–C) In the Green caudate multiome cohort, the same 127 donors contributed both RNA and ATAC data in both SPN classes. Each local STR score uses the 31 genes measured in the indicated SPN class. I compared it with RNA and local accessibility of the corresponding receptor in that class. These analyses address local striatal associations only. I included 61 controls and 66 donors with alcohol use disorder, each with at least 50 nuclei in each class. Covariates included age, sex, diagnosis, pool, and class-specific log nucleus counts, log RNA and ATAC depth, transcription start site enrichment and striosome fraction. Some age assignments were inferred in the source analysis. The DRD2 measurement sums two GRCh38 peaks (chr11, 113473878–113474920 and 113474974–113475808). DRD1 uses one peak (chr5, 175443927–175445163).

(Figure 4D) I compared signed partial Pearson correlations across the same donors. Δr is the D2 correlation minus the D1 correlation. Each assay uses a Dunn–Clark test and Zou 95% interval. For RNA minus ATAC in D2 and D1 SPNs (B and C) and the difference between the two signed contrasts (D), I calculated unadjusted 95% intervals and nominal two-sided P values using a t approximation and delete-one-donor jackknife standard errors. I used 90 degrees of freedom (127 donors minus a design rank of 36 minus one). As a sensitivity analysis I used the 2.5th and 97.5th percentiles from 5,000 paired donor bootstrap draws (seed 87555). I refitted nuisance regressions within each draw and donor deletion while keeping panel selection, weights and initial scaling fixed. Individual correlation P values use two-sided partial-correlation t tests. The two within-class differences in Figure 4B and C use a separate two-test Holm correction. Other P values are nominal. In the scatterplots, each point represents one donor and lines show least-squares fits.

All scores use the retrospective BICAN-only selection and the first principal component weights learned in the BICAN caudate head. Neither SEA-AD nor Green contributed to these weights or the ranking of these 31 genes. The original multi-cohort gene list differs. The signed differences describe observed correlations, without correction for measurement error. Split-half values are partial correlations of each receptor measurement between disjoint halves of nuclei from the same donors. Low ATAC reproducibility, unequal peak counts and RNA-specific shared noise limit cross-assay interpretation. These results cannot establish a regulatory step, an anatomical projection, or an association between cortical RNA and caudate accessibility.

## Reproduction

Run check_data.py in the parent directory to verify the intervals and P values from the aggregate estimates and standard errors. For the three cross-assay tests, the primary intervals are lo and hi. Sensitivity intervals are boot_lo and boot_hi. In within_class.csv, p_jack is the nominal two-sided P value and holm_jack_2 the adjusted P value. The columns starting with zou_ and the columns p_dunn_clark and z_dunn_clark are retained as alternate analyses. In contrasts.csv, the RNA and ATAC rows use the assay-specific methods above. Only the RNA_minus_ATAC row uses the jackknife t approximation. The file halves/sensitivity.csv repeats the latter comparison with the full outcome and each half-sample outcome.

The plotting script draw.py also needs the source plotting values. The donor-level values are excluded from Data S1.

Optional re-derivation requires the previously unpacked Striatum31_analysis directory, including its input data, Python modules, dependencies and out/BICAN_reselected.csv. From the caudate folder run

    python derive.py /path/to/Striatum31_analysis
    python within_class.py /path/to/Striatum31_analysis
    python halves/green_halves.py /path/to/Striatum31_analysis

Rows of points.csv are sorted separately within plots. Row order cannot link donors across plots. Preserve source terms, acknowledgements and citation requirements in the overall README.
