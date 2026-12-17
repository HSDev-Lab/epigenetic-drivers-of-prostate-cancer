# Epigenetic drivers of prostate cancer

Analysis scripts for methylation, cell-free DNA, single-cell RNA sequencing and spatial transcriptomics. The repository contains code only. The scripts require authorised access to study inputs. Some scripts generate patient-level tables and labelled figures.

## Running the scripts

Run scripts from the repository root. Set `MEVOTYPE_DATA_ROOT` in your shell to the approved data directory. Both R and Python use `data/` under the repository root if the variable is unset. Keep restricted material outside the checkout wherever possible.

```sh
# Replace the example with the location of your authorised inputs.
export MEVOTYPE_DATA_ROOT="/path/to/approved/study-inputs"
Rscript Main_Figures/Fig1.R
```

In R, `mev_data("inputs", "file.csv")` resolves a path under that directory. Python scripts use the same root with `pathlib`. Set `MEVOTYPE_CONDA_ENV` only if the single-cell workflow needs a specific Conda environment.

| Directory | Contents |
| --- | --- |
| Main_Figures, Supp_Figures | Scripts for the main and supplementary panels |
| Methyaltion | Methylation analysis and figure reconstruction. The folder retains its original spelling. |
| cfDNA | Plasma methylation and cell composition analyses |
| scRNA | Single-cell reference processing and analysis |
| spatial_transcriptomics | Spatial analyses, including Visium HD |
| R | Shared path and private input checks |

## Required private inputs

File names below are relative to the data root. The scripts specify the remaining input names. Install the packages imported by the relevant script before running it.

- Figures 1 and 6 require `excluded_patient.txt` containing the single study-approved exclusion ID. The scripts stop if the file is missing or malformed.
- The cfDNA analysis requires `cfDNA/outcomes.tsv` with columns `sampleID` and `relapse`. Supply one row per ID and use the labels `relapse` and `no relapse`. IDs are text, including leading zeros. Missing outcomes stop the analysis.
- The atlas DMR script uses `Atlas/Prostate_Atlas/samples.tsv` with columns `filename`, `group`, `cell_type`, `compartment` and `tissue` in that order. Use one row per beta file in the adjacent `Beta/` directory. The manifest controls matrix column order. Groups 1 through 6 correspond to basal, luminal, immune, endothelial, fibroblast and smooth muscle cells.
- The submission scripts use `inputs/`, `definitions/`, `cohorts/`, `ICGC/` and `DMR_calling/`. The supplementary workbook for EFig8 is `Supplementary_table.xlsx`. The external single-cell file uses the basename `Apostolov_et_al_2024.h5ad`.

## Additional dependencies

The study-specific helper code below must be obtained separately from an authorised source. Check the source of any file before loading it.

- `Methyaltion/shared_data.R` supplies the original figure's MEvotype levels and colours.
- `methylation_helpers` must provide `load_methylation_frequencies`, `covariance_blocks` and `extract_blocks`. The loader takes full file paths in the supplied order.
- The external single-cell analysis sources `Atlas/scRNA_prostate/H5ad/LoadH5Seurat_v5.R` under the data root.

## Handling outputs

Run analyses in an approved workspace. Figure scripts can write outputs in the working directory. Other scripts write under the data root, including `results/` and processed data directories. Check the output paths before running a script. Review generated tables, figures, logs and filenames before sharing them.

Git ignores data, outputs and local configuration by default. Review staged scripts for embedded records and identifiers before committing. Never commit private input files or use forced staging to override these exclusions.
