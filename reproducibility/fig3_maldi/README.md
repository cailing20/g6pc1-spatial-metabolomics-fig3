# Fig. 3 Spatial MALDI Analysis Bundle

This directory contains the curated Fig. 3 spatial metabolomics analysis used in the G6PC1 zonal knockout manuscript.

## Included components

- `Fig3_full_workflow.html`
  Narrative overview of the Fig. 3 analysis workflow and representative output panels.
- `Fig3_spatial_metabolomics_methods.html`
  Methods-oriented description of the Fig. 3 analysis.
- `scripts/run_fig3_pipeline.R`
  Entry point for rebuilding the curated Fig. 3 workflow.

## Figure scope

The bundle covers the MALDI-ToF analyses presented in Fig. 3:

- glycogen ion images centered on `m/z 1175`
- glucose-6-phosphate spatial images
- pseudobulk tile-level PCA
- tile-level heatmaps

The current manuscript legend states:

> "MALDI-ToF metabolomics images with pseudobulk binning to demonstrate spatial patterning of (a) glycogen (MW: 1175) and (b) G6P. Red bins were used for downstream (c-d) PCA and (e-f) heatmap analysis."

## Provenance

The curated scripts were assembled from the original project workspace so that the final Fig. 3 workflow can be inspected and reproduced more directly.

### Glycogen arm

- Upstream macroscopic masking was generated in `script/segment_glycan_and_glycogen.R`
- Manuscript plotting logic came from `script/manuscript/manuscript_figures_glycogen_only.R`
- The plotting workflow uses `work/Glc/macroscopic_mask.rds`

### Small-molecule and lipid arm

- The macroscopic exclusion mask in `work/smlip_PC/macroscopic_mask.rds` follows the parameterization in `script/segment_smlip_by_G6p.R`
- PCA-based masking and `smlip_with_mask.csv` were generated in `script/segment_smlip_by_PCA.R`
- Manuscript plotting logic came from `script/manuscript/manuscript_figures_smlip_03102026.R`
- The plotting workflow uses `work/smlip_PC/smlip_with_mask.csv`, `pbp/smlip_tic.csv`, and `work/smlip_PC/macroscopic_mask.rds`

The final small-molecule figure therefore combines two upstream masking steps:

1. a G6P-based macroscopic exclusion mask
2. a separate PCA-derived inclusion mask stored in `smlip_with_mask.csv`

## Contents

- `data/file_manifest.csv`
  Manifest of the processed inputs and source scripts used in the Fig. 3 workflow.
- `data/README.md`
  Notes on the processed inputs needed for reproduction and deposition.
- `scripts/fig3_helpers.R`
  Shared helper functions used across the cleaned scripts.
- `scripts/mask_helpers.R`
  Self-contained mask construction helpers copied from the original workflow.
- `scripts/fig3_config.R`
  Parameter tables used for the saved mask objects.
- `scripts/00_build_smlip_macroscopic_mask_from_g6p.R`
  Rebuilds the small-molecule macroscopic mask.
- `scripts/01_build_smlip_pca_masked_matrix.R`
  Rebuilds `smlip_with_mask.csv`.
- `scripts/02_build_glycogen_macroscopic_mask.R`
  Rebuilds the glycogen-side macroscopic mask.
- `scripts/03_render_fig3_smlip_matched.R`
  Recreates the manuscript-style small-molecule panels.
- `scripts/04_render_fig3_glycogen_matched.R`
  Recreates the manuscript-style glycogen panels.
- `scripts/05_export_smlip_supplemental_workbook.R`
  Exports the tile-level small-molecule matrices used for the Fig. 3 PCA and heatmap panels as a supplemental workbook.

## Data availability

Large processed matrices and derived mask objects are not duplicated in version control. The files listed in `data/file_manifest.csv` should be deposited separately alongside this code repository.

## Interpretation

- The cleaned scripts preserve the original analysis choices as closely as possible rather than redesigning the workflow.
- The `00` to `05` scripts supersede earlier prototype scripts for reproducing the manuscript panels and preparing the supplemental small-molecule export.
- The workflow remains partly empirical, particularly in the masking steps, and is documented here as a pragmatic quality-control and exclusion procedure.
