# Fig. 3 Spatial MALDI Reproducibility Bundle

This folder reorganizes the Fig. 3 spatial metabolomics analysis into a small, deposit-friendly bundle without changing the original working scripts.

## Start here

- `Fig3_full_workflow.html`
  Read this first for a human-readable overview of the complete Fig. 3 workflow.
- `Fig3_spatial_metabolomics_methods.html`
  Use this for manuscript-facing methods language.
- `scripts/run_fig3_pipeline.R`
  Use this to rerun the full bundle end-to-end.

## What this bundle covers

- Fig. 3a: glycogen ion image at `m/z 1175`
- Fig. 3b: glucose-6-phosphate (G6P) ion image
- Fig. 3c-d: pseudobulk tile-level PCA
- Fig. 3e-f: tile-level heatmaps

The figure legend in the current manuscript states:

> "MALDI-ToF metabolomics images with pseudobulk binning to demonstrate spatial patterning of (a) glycogen (MW: 1175) and (b) G6P. Red bins were used for downstream (c-d) PCA and (e-f) heatmap analysis."

## Why this bundle exists

The original analysis is distributed across exploratory scripts, preprocessing scripts, and manuscript-specific plotting scripts. This bundle makes the provenance clearer by separating:

1. Upstream preprocessing that created reusable processed inputs
2. Fig. 3-specific panel generation from those processed inputs
3. Methods text that can be adapted directly into the manuscript

## Folder contents

- `Fig3_spatial_metabolomics_methods.Rmd`
  Readable narrative version of the workflow, with manuscript-ready methods text.
- `data/file_manifest.csv`
  Manifest of the processed inputs and original source scripts.
- `data/README.md`
  Notes on which existing files should be included in a deposition package.
- `scripts/fig3_helpers.R`
  Shared helper functions used by the cleaned Fig. 3 scripts.
- `scripts/mask_helpers.R`
  Self-contained mask construction helpers copied from the original workflow.
- `scripts/fig3_config.R`
  Parameter tables used for the saved mask objects.
- `scripts/00_build_smlip_macroscopic_mask_from_g6p.R`
  Rebuilds the small-molecule `macroscopic_mask.rds` from `pbp/smlip_pbp.csv`.
- `scripts/01_build_smlip_pca_masked_matrix.R`
  Rebuilds `smlip_with_mask.csv` from `pbp/smlip_pbp.csv`.
- `scripts/02_build_glycogen_macroscopic_mask.R`
  Rebuilds the glycogen-side `macroscopic_mask.rds`.
- `scripts/03_render_fig3_smlip_matched.R`
  Recreates the manuscript-style small-molecule Fig. 3 panels.
- `scripts/04_render_fig3_glycogen_matched.R`
  Recreates the manuscript-style glycogen Fig. 3 panels.
- `scripts/run_fig3_pipeline.R`
  Runs the upstream mask generation and downstream panel rendering in sequence.

## Provenance summary

### Glycogen arm

- Upstream macroscopic masking was generated in `script/segment_glycan_and_glycogen.R`
- Fig. 3 glycogen plotting logic came from `script/manuscript/manuscript_figures_glycogen_only.R`
- The manuscript script uses the processed mask object `work/Glc/macroscopic_mask.rds`

### Small-molecule / lipid arm

- The macroscopic exclusion mask in `work/smlip_PC/macroscopic_mask.rds` matches the parameterization in `script/segment_smlip_by_G6p.R`
- PCA-based masking and `smlip_with_mask.csv` were generated in `script/segment_smlip_by_PCA.R`
- Earlier zonation work was explored in `script/step2_local_zonation_smlip_from_pca_mask.R` and `script/step2.1_local_zonation_byG6p_smlip_from_pca_mask_TIC_norm.R`
- Fig. 3 plotting logic came from `script/manuscript/manuscript_figures_smlip_03102026.R`
- The manuscript script uses `work/smlip_PC/smlip_with_mask.csv`, `pbp/smlip_tic.csv`, and `work/smlip_PC/macroscopic_mask.rds`

This means the final small-molecule figure combines two upstream masking steps:

1. a G6P-driven macroscopic exclusion mask
2. a separate PCA-derived inclusion mask stored in `smlip_with_mask.csv`

## Recommended deposition strategy

Use this repository for code, documentation, and lightweight preview outputs. Deposit the large processed inputs listed in `data/file_manifest.csv` separately. That is enough to reproduce the Fig. 3 panels without shipping the full exploratory workspace inside Git.

If you also want end-to-end preprocessing reproducibility, include the upstream source tables listed in the manifest and run the `00` to `04` scripts in sequence, or use `scripts/run_fig3_pipeline.R`.

## Notes on interpretation

- The newer `00` to `04` scripts supersede the earlier prototype scripts in this bundle because they more closely mirror the actual manuscript outputs.
- The cleaned scripts intentionally preserve the existing analysis choices rather than redesigning the workflow.
- Where the original scripts contained exploratory branches or unused code, this bundle keeps only the branches directly relevant to Fig. 3.
- The R Markdown is meant to be readable by collaborators first, and executable second.
