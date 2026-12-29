# Figure S3 and the Menon diagnosis interaction

This directory contains the RNA analysis scripts for the exploratory Parkinson’s disease analysis. The analysis uses anterior cingulate cortex (CING) or middle temporal gyrus (MTG) and putamen (PUT) from the same donors. Only the BICAN_only panel was used for the reported results. The 75 cases with CING and 74 with MTG overlap. The diagnosis interaction uses CING, 75 cases and 18 controls.

## Check the submitted statistics without downloading source data

With Python, NumPy, pandas and SciPy, unzip DRD2_Data_S1.zip and run this command from the directory containing this README. Replace the example directory with the folder that contains the extracted data subdirectory.

    python check_s3.py /path/to/extracted_Data_S1

This checks the 24 published sensitivity rows, the signed differences, confidence limits, two-area Holm correction and the HC3 interaction test from the aggregate tables. It does not refit the donor-level model.

## Refit from source data

Source records include [Menon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13001318/), [supplementary workbook](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13001318.1/media-2.xlsx), worksheets 1 and 11, and [IGVF](https://data.igvf.org/). The workbook supplies the metadata and file accessions. Code relies on the study release and matching IGVF schema. Access is subject to the source providers’ terms. No individual records or original expression matrices are distributed here.

Use an isolated copy on Linux with Python 3.12, GNU g++, Bash, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and openpyxl 3.1.5. These are the original analysis versions. Allow approximately 30 GB of downloads and adequate local scratch storage. The script downloads the annotation and RNA files in batches. It deletes each downloaded RNA archive in analysis/raw after conversion and keeps derived files in the analysis directory. Use only caches generated locally by these scripts, particularly the pandas pickle. Keep all generated intermediate files private and follow the source study’s data use terms.

    bash refit_from_source.sh
    python check_s3.py /path/to/extracted_Data_S1 --match-refit

The optional switch `bash refit_from_source.sh --plot-inputs` additionally writes local residuals for panels A and B in analysis/work/plot_inputs. Data S1 draw.py expects those files named CING.csv and MTG.csv under data, along with other study inputs. Do not redistribute donor-level residuals.

## Source code and scope

- The analysis/ files pd_paired.py, grab.py, process.py and select.cpp retrieve the sources, align cell annotations and verify RNA counts and detected features. In the sample with unreadable barcodes, process.py uses pairs of counts and detected features that uniquely match in both tables.
- pseudobulk.py aggregates the original cell labels and calculates the delta-method sampling covariance. model.py builds the design, residualises the measurements and fits the diagnosis interaction with HC3 standard errors. The input CSVs contain the original gene order and weights. weights.csv supports the earlier comparison panel in the original routines. Only BICAN_only.csv supplies the reported STR weights.
- withinPD.py computes the paired difference between D2 and D1 correlations, both before and after adjusting for the reliability of the cortical score and receptor measurements. inference.py supplies the dementia-stratified donor jackknife. The correction assumes independent sampling errors across tissues. It is not a hierarchical model. reviewPD/cell_composition.py adds composition and technical covariates. Use the BICAN_only rows with models base, base_all, technical and technical_all in reviewPD/PD_composition.csv for Data S1 data/sensitivity.csv.
- refit_from_source.sh and analysis/refit_s3.py are review drivers that call the original analysis functions for the reported comparisons. They omit unrelated ATAC, bootstrap and secondary analyses from the original study workspace. analysis/results/interaction.csv contains the nominal HC3 test for the case-control interaction in Data S1. The auxiliary p_holm_6 field in the archived table pertains to an earlier six-test family outside the manuscript. The refit driver does not recalculate that auxiliary field.
- check_s3.py is a reviewer utility. The offline checks do not require network access. Access to public repositories is needed only when reconstructing study inputs. File accessions and API responses may change.
