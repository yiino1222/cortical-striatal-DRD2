# Cortical gene expression and striatal DRD2 in human donors

**A shared cortical transcriptional state tracks DRD2 expression in human striatal projection neurons**

Yusuke Iino · International Institute for Integrative Sleep Medicine (WPI-IIIS), University of Tsukuba

This repository provides custom analysis scripts, gene sets and aggregate results. It covers BICAN, the Seattle Alzheimer’s Disease Brain Cell Atlas (SEA-AD), and the Green and Menon cohorts. The unit of inference is the donor. The analyses test covariation of RNA abundance across individuals.

## Check the main results

Download and extract the repository. Open a terminal in the directory containing this README. Use Python 3.12 in an isolated environment.

```sh
python -m pip install -r requirements.txt
python check_results.py
```

With NumPy, pandas and SciPy installed, this check runs locally with no network connection, data download, account, password or access token. The script reads the supplied tables and writes temporary files only. Successful completion prints **All aggregate checks passed**. It stops at a failed check. Run with Python assertions enabled.

The six checks cover gene selection and module overlap, within-striatum correlations, the eight-module receptor screen and target substitutions, common and relative score components, the caudate RNA–accessibility contrast, and the Parkinson’s disease analyses. See [expected output](CHECKS.txt). The checks recompute statistics from summaries. They cannot recreate donor-level measurements or refit a model from single nuclei.

## Map of analyses

| Question | Analysis code | Results and inputs |
|---|---|---|
| Which genes met the regional selection rule and how were the weights learned? | [BICAN and SEA-AD](core/README.md) | [15,277 genes](DRD2_Data_S1/data/gene_screen.csv.gz) and [31 weights](DRD2_Data_S1/data/genes.csv) |
| Does cortical clustering recover the selected genes? | [Cortical clustering](DRD2_Data_S1/cortex/extract.py), [permutation test](DRD2_Data_S1/permutation/README.md) and [disjoint screens](DRD2_Data_S1/split/DISJOINT.md) | [Module assignments](DRD2_Data_S1/data/cortical_membership.csv) |
| Does the signal extend across the cortex? | [Scores and matched sets](core/matched.py) and [regions](core/regions.py) | [Regional results](DRD2_Data_S1/data/regions.csv) |
| Which receptor genes correlate with the cortical module? | [Eight-module screen](DRD2_Data_S2/ctxblind/README.md), [target substitution](DRD2_Data_S2/gpcr/README.md) | [3,544 tests](DRD2_Data_S1/data/module_gpcr_scan.csv) |
| Do the receptor transcripts covary directly within D2 neurons? | [Post hoc analyses](DRD2_Data_S1/direct/README.md) | [Twenty comparisons](DRD2_Data_S1/direct/direct_D2_pairs.csv) |
| How do local RNA and chromatin contrasts differ? | [Caudate analyses](green/README.md) | [Correlations and contrasts](DRD2_Data_S1/caudate/data/) |
| Does the association persist in the Parkinson’s disease cohort? | [Menon analyses](menon/README.md) | [Sensitivity](DRD2_Data_S1/data/sensitivity.csv) and [interaction](DRD2_Data_S1/data/interaction.csv) |
| Which variation is shared by the cortical scores? | [Component calculations](DRD2_Data_S2/analysis/components.py) | [Component tests](DRD2_Data_S2/analysis/component_tests.csv) |

## Refit from source data

The [Data S1](DRD2_Data_S1/README.md) and [Data S2](DRD2_Data_S2/README.md) directories include the manuscript tables and original analysis and plotting scripts. The additional directories `core`, `green` and `menon` supply the relevant source functions and adapted drivers. Use those directories’ instructions for refitting. The original supplement guides refer to separate ZIP files. Use the two extracted directories included here. References to STAR Methods correspond to the Methods section in the preprint. Paths in the original scripts refer to local working directories. For example, in a POSIX shell, from the repository root, run

```sh
export S1="$PWD/DRD2_Data_S1"
export S2="$PWD/DRD2_Data_S2"
export CORE="$PWD/core"
```

Install optional dependencies using `python -m pip install -r requirements-analysis.txt`. Check each directory guide for other tools, including a C++ compiler for Menon processing. Work in a separate private directory, since some analysis scripts generate donor-level intermediates or overwrite intermediate tables. Do not publish these working directories.

Refitting requires access to the source cohorts and the study-specific aligned pseudobulks described in the manuscript Methods and input guides. Donor-level matrices, clinical records, split assignments, any access credentials and the full upstream harmonisation workflow are outside this release. Some plots require donor-level coordinates. The archive is not a one-command reproduction from raw reads.

- [BICAN release](https://doi.org/10.5281/zenodo.24403272) and [cohort study](https://doi.org/10.1016/j.cell.2026.10.026). NIH UM1MH130966 supported generation of the source data.
- [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data) and [Allen Brain Cell Atlas](https://github.com/AllenInstitute/abc_atlas_access). The manuscript identifies the releases.
- [Green caudate study, GSE277313](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277313).
- [Menon study](https://doi.org/10.64898/2026.03.05.709922) and [IGVF](https://data.igvf.org/).
- [Human Protein Atlas](https://www.proteinatlas.org/about/download) for receptor classification.

Follow source-specific terms, access and attribution requirements. The archive does not grant rights to redistribute the underlying data. Do not attempt to identify individuals.

## Verification during preparation

Prepared inputs reproduced the BICAN selection and weights, assignments for all 11,674 cortical genes, matched gene sets, SEA-AD receptor statistics and module and target screens, and eight caudate analysis tables. For the Menon analyses, the checks covered the archived sensitivity estimates and diagnosis interaction. The full Menon download, the optional four-file regional input extraction and the original donor splits were not repeated for this release.
