# BICAN training and SEA-AD analyses • Figures 1–3 and associated controls

This supplement contains the study's Python analysis code, adapted to use local paths. It retains the BICAN-only STR panel used in the manuscript. Older discovery panels and unrelated cohorts were removed from these scripts. The analysis begins with harmonised donor pseudobulks. It does not include donor records, source archive acquisition or the original upstream harmonisation workflow. For the analysis population, filtering and release details see STAR Methods. Data S1 and S2 include aggregate tables and additional code.

## Run from a private working directory

Use Python with NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0. Set CORE to the absolute path of this folder, S1 and S2 to the extracted Data S1 and S2 roots. Prepare the six files below in a fresh working directory under `data/`. Use the original gene and donor order for exact bootstrap and randomisation comparisons. Keep all working files private.

```sh
mkdir -p out
cp "$S1/data/cortical_membership.csv" out/membership.csv
python "$CORE/train.py"
python "$CORE/matched.py" "$S1"
python "$CORE/sea_receptors.py" "$S2"
python "$CORE/verify.py" "$S1"
```

- `train.py` combines the original transfer and axis31 routines. The regional correlation contrasts generate 15,277 eligible genes and the caudate PC1 coefficients in `out/BICAN_reselected.csv`. A ranking value of 1 flags candidates failing the positive-contrast requirement in any region. Use `out/regional_tests.csv` for actual regional P values.
- `matched.py` estimates STR, CTX-only and mutually adjusted associations. `control_genes.txt` gives the archived 5,349 symbol eligibility list shared with the PD analysis for matched resampling. `menon_holm_inputs.csv` supplies eight aggregate records used only in the two auxiliary Holm columns. Each family includes four BICAN/SEA-AD tests and two Menon tests per predictor. Optional `--plots` writes standardised residuals for local plotting, including `out/SEA.csv`. These are donor-level values. Never share them or substitute this file for the input metadata.
- `sea_receptors.py` evaluates receptor ranks, dopamine controls and bootstrap stability. `verify.py` compares regenerated results against Data S1. On the study inputs, all three regional contrasts and P values for 15,277 genes, 31 weights, 16 score rows, 9,999 matched correlations, 1,087 receptor rows, five dopamine comparisons and both GPCR bootstrap rows passed. This check uses archived cortical membership.

## Pseudobulk input format

| File in data/ | Content |
|---|---|
| genes.csv | Ordered BICAN gene annotation, columns `gene,span` (18,307 genes, genomic span in bases). |
| meta.csv | BICAN columns `donor,age,sex,bank,rqs,pmi`. Use numeric sex, categorical bank and missing PMI as blank. |
| spn.csv.gz | One row per BICAN donor and group. Columns `donor,group,n,umi,frac_contamination,assay4,strio`. Groups are DFC_L23 and each of CaH, Pu, NAC suffixed _D1 or _D2. Supply nucleus counts, total library UMI before feature restriction, summed contamination estimates, GEM-X nucleus counts and striosome counts. The last three are divided by n in the design. |
| spn.npz | `planes` is uint8, ordered byte × gene × sample, shape (4, 18307, 884). For uint32 counts C in sample × gene order, encode with `np.stack([(C >> (8*j)).astype('uint8').T for j in range(4)])`. Rows follow spn.csv.gz. |
| SEA.csv | One row per SEA-AD donor in the same order as SEA.npz. Columns `donor,age,male,pmi,grade,rin,xdepth,depth1,depth2,n,n1,n2,patch1,patch2,multi,multi1,multi2,study`. Grade is ordinal AD neuropathologic change. Depths are natural logs of UMI per nucleus. n, patch and multi denote nucleus counts, patch fractions and multiome fractions. Unsuffixed measures refer to cortical layer 2/3, 1 and 2 to caudate D1 and D2. |
| SEA.npz | Unicode vectors `donors,genes` and integer UMI count arrays `pfc,d1,d2` (40 × 36,601 each). `B` is the float matrix of eight columns from age through depth2 in the order above. The gene order must agree with the zero-based features in Data S2/gpcr/mapped.csv. |

## Additional analyses

To regenerate cortical modules, install NetworkX 3.5. Copy `$S1/cortex/extract.py` and `$CORE/base.py` into the working directory and run `python extract.py` instead of copying membership. Data S1 contains the overlap, permutation and disjoint-split analyses. Exact split replication additionally requires study split assignments.

For regional analyses, install h5py and obtain the four SEA-AD Multiregion 2026 pseudobulk H5AD files identified in `regional_inputs.py`. Save them as L23-IT.h5ad, L4-IT.h5ad, L5-IT.h5ad and L6-IT.h5ad in a local directory H5. Run `python "$CORE/regional_inputs.py" "$H5"` followed by `python "$CORE/regions.py"`. The local intermediate `out/inputs.csv.gz` contains donor data. Aggregate outputs go to `out/tables/`. This optional H5AD branch was not rerun during packaging.

For Data S2 controls, use the same private working directory. The copy of paired2.py writes results alongside itself.

```sh
cp "$CORE/base.py" .
python "$S2/gpcr/gpcr_control.py" --analysis "$PWD" --source "$S1/data" --mapped "$S2/gpcr/mapped.csv" --out out/gpcr
python "$S2/ctxblind/scan_modules.py" --sea data/SEA.npz --data "$S1/data" --mapping "$S2/gpcr/mapped.csv" --out out/modules
mkdir -p out/paired
cp "$S2/targets/paired2.py" out/paired/
python out/paired/paired2.py "$PWD" "$S1/data" "$S2/gpcr/mapped.csv"
```

During packaging, the target-swap, eight-module and paired-target runs were compared with the corresponding Data S2 tables. All five target-swap tables, four module tables (including all 3,544 associations) and both paired-target tables agreed at the verification tolerances (relative 1e−7, absolute 1e−9).
