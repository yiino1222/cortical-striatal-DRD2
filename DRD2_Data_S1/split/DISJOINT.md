# Separate donor groups for cortical and striatal discovery

This exploratory sensitivity analysis addresses whether shared donors alone explain enrichment of the striatal gene panel in the cortical module. It uses a pre-existing BICAN partition in both directions. It repeats gene selection from scratch, so the tested panel members can differ from the full-sample 31.

## Partition

Among 144 eligible BICAN DLPFC L2/3 IT donors, the archived split labels 58 as discovery, 56 as test and 26 as extension. Four additional cortical donors have no label and no paired striatal observations. In the first direction, only the discovery group contributes to cortical clustering. The other 82 donors with eligible paired tissue contribute to striatal selection. In the reverse direction, all 86 remaining cortical donors contribute to clustering and the 58 discovery donors contribute to striatal selection. Within either direction, no donor contributes to both screens. The two directions reuse the same BICAN cohort. They are sensitivity analyses and provide no independent replication cohort.

## Methods

- CTX clustering uses exclusively DLPFC L2/3 IT RNA in the cortical training group. As in the full-sample analysis, at least 80% of donors must reach 1 CPM after the fixed exclusions of DRD1–5 and selected sex-chromosome markers. Residualise log₂(1 + CPM) using the original demographic and technical terms fitted anew within each subset. Standardise gene residuals, clip at ±3 SD, then standardise again. Link each gene to up to 25 most positively correlated neighbours with r ≥ 0.30, using undirected edges weighted by r⁴. Run Louvain clustering with resolution 1 and seed 2714. Keep modules with at least 40 genes. C01–C09 refer to descending size in each subset.
- STR selection starts afresh among eligible genes in each striatal subset and uses all three regions. Refit the original region-specific covariate models in the subset. For each gene, compare its within-D2 partial correlation with DRD2 against its within-D1 partial correlation with DRD1, using the two-sided Dunn–Clark test of dependent correlations. Retain genes with positive signed differences in all three sites. Rank by each gene’s largest regional P, smallest first. Select 31. No cortical gene-expression values enter STR ranking. The original adjustment includes frontal sample QC measures.
- Test all nine CTX modules in each direction. For description only, the full-cohort M02 counterpart is the module with largest Jaccard similarity to the archived M02 gene set, defined as the intersection size divided by the union size. No DRD2 value, full-cohort label, or STR gene is used to form the de novo CTX modules. In both directions C02 was closest to full M02 and independently returned the smallest overlap P. Full-cohort similarity provides a retrospective annotation.
- Each test uses the exact one-sided upper tail of a hypergeometric distribution. For each background separately, N is the number of genes eligible in both screens, K is the number of those genes in the module, R is the number of selected STR genes in the background, and D is the observed overlap. Expected overlap equals R × K / N. The primary background includes all genes passing expression and annotation filters. An alternative restricts the background to genes with positive D2-minus-D1 contrasts in all three regions. Bonferroni correction covers nine modules per direction or all 18 tests across the two directions, within each background. The exact test assumes exchangeable gene membership conditional on fixed margins and does not account for gene–gene dependence.

## Results

| CTX donors | STR donors, unique (caudate / putamen / accumbens) | De novo module size | Jaccard with M02 | Overlap among jointly eligible panel genes | Expected | Fold | P, Bonferroni across 18 |
|---|---|---|---|---|---|---|---|
| 58 | 82 (79 / 67 / 50) | 1,850 | 0.544 | 25/30 | 4.74 | 5.27 | 9.27 × 10⁻¹⁵ |
| 86 | 58 (55 / 45 / 35) | 1,871 | 0.605 | 17/31 | 4.96 | 3.43 | 1.36 × 10⁻⁵ |

In the first direction, SHB was among the 31 selected STR genes but did not meet CTX eligibility. Conditioning on all three regional contrasts being positive gives adjusted P values of 2.85 × 10⁻¹⁰ and 9.05 × 10⁻⁴. The two reselected STR panels had three genes in common (CORO2B, SPEG and ADORA1), or 3/31 (9.7%) with Jaccard similarity 3/59 (0.051). The panels from 82 and 58 STR donors respectively shared 16/31 and 5/31 genes with the full-sample STR panel. In the reverse direction C01 also contained 13 of the 31 genes (adjusted P = 0.0175 in the primary background). These results support enrichment at the level of a cortical coexpression module. They give weaker support to stable individual gene identities or exclusivity of the enrichment. Small striatal subsets, particularly the 35 accumbens donors with covariate rank 23, limit precision.

## Reproduction

Run this command from the directory containing disjoint.py. Supply the unpacked BICAN_DRD2_analysis archive, including its original data and out/membership.csv, as the argument.

    python disjoint.py /path/to/BICAN_DRD2_analysis

The script writes disjoint_results.csv, disjoint_sets.csv and disjoint_modules.csv.gz beside itself. Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, NetworkX 3.5. The original extract.py produced byte-identical membership tables on repeat full-sample analysis with this environment. All nine CTX modules from the 58-donor discovery subset also matched the archived all_split_weights.csv exactly. If software versions or floating-point implementations differ, graph partitions may change.
