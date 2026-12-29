# Caudate analyses for Figures 2G and 4

These files complement the three analysis scripts in the caudate folder of Data S1. Tested with Python 3.12, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0. Run the commands from this folder. Replace S1_DIR with the extracted directory containing caudate and its data subdirectory. No web service or account is used by the scripts.

## Aggregate check

    python check.py --s1 S1_DIR

The three aggregate matrices here contain correlations across donors after covariate adjustment. Rows and columns denote measurements. The check reproduces the SEA-AD frontal–caudate and local D2 associations, four Green RNA and ATAC correlations, the two between-class contrasts with Dunn–Clark tests and Zou intervals, the within-class and cross-assay point contrasts, and split-half receptor correlations. The D2 minus D1 estimates are 0.97952 for RNA and −0.02954 for accessibility. For checks of t intervals based on reported jackknife standard errors, run check_data.py in Data S1. Summary matrices cannot reconstruct donor resampling.

## Optional refit from prepared pseudobulks

    python refit.py --s1 S1_DIR --inputs INPUT_DIR

The driver runs the unmodified Data S1 scripts derive.py, within_class.py and halves/green_halves.py in a temporary copy. It checks eight output tables including uncertainty estimates and 5,000-draw bootstrap intervals against Data S1. The original plotting routine writes residual pairs inside the temporary folder, which is removed on completion. The driver uses the BICAN-only weights in caudate/data/STR.csv, identical to the gene and weight columns in the original BICAN_reselected.csv. It fits no new gene weights.

The file inference.py is the original statistical module. The file transfer.py includes the original active functions from base.py, loading.py, axis31.py and transfer.py, plus a reduced loader for these two cohorts. It avoids preloading unrelated BICAN discovery inputs. All eight tables matched when rerun on the prepared inputs. To rebuild the aggregate matrices separately, use a fresh destination.

    python matrices.py --s1 S1_DIR --inputs INPUT_DIR --out NEW_DIR
    python check.py --s1 S1_DIR --matrices NEW_DIR

## INPUT_DIR

Full refits start from the study's prepared inputs. These five intermediate files are not distributed with this code. This is not a raw-data import pipeline. Source studies, eligibility, access conditions and covariates are described in the manuscript and Data S1. Keep the same row order within a cohort across matrices and metadata. All NPZ arrays are numeric, boolean or string arrays and load without pickle.

- genes.csv provides the ordered BICAN gene column. Intersection with SEA-AD gene symbols in BICAN order gives 17,891 genes.
- SEA.npz has genes and count matrices pfc, d1 and d2 for 40 donors × 36,601 genes. B holds eight covariates in the same order of donors, covering age, sex, postmortem interval, AD neuropathologic change, cortical RNA integrity and log mean RNA depth for the three populations.
- local.csv contains 127 Green donors with male, aud, Age, pool and class-specific fields. D1 and D2 store nucleus counts. Each prefix has _umi and _atac for mean depths, _tss for transcription start site enrichment and _Striosome for compartment counts. The analysis uses the reconstructed ages described in Methods.
- local.npz contains genes, peaks and existing disjoint nucleus halves by donor, compartment and SPN class. Keys combine assay (R for RNA, A for ATAC), cell class (D1 or D2) and half (0 or 1). For example, RD20 contains the subset RNA counts for D2 nuclei in half 0 and RD20_depth holds full RNA totals across 36,601 genes. ATAC depths use all 30,862 common peaks. The analysis uses columns 4 and 5 for DRD2 and column 0 for DRD1 in the seven-column peak subset, indexed from zero. The loader checks all three coordinates. The original RNA subset contains 3,462 genes. MAP3K12, FUS and IKBKB lack split counts, so the split analysis evaluates receptor measurements only.
- green_wide.npz contains unsplit D1 and D2 count matrices with 127 rows and 17,891 columns in the intersection order, and the observed gene mask. All 31 score genes are present. Denominators come from local.npz.

The exact nucleus partitions and reconstructed metadata are necessary to duplicate all numerical results. The aggregate checks require neither these arrays nor donor identifiers.
