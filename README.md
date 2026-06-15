# Spatial Metabolomics Fig. 3 Analysis

This repository contains the spatial metabolomics analysis used for Fig. 3 of the G6PC1 zonal knockout manuscript, together with a cleaned reproducibility bundle for the MALDI-ToF panels and downstream pseudobulk analyses.

The main paper-oriented materials are collected in `reproducibility/fig3_maldi/`.

## Main files

- `reproducibility/fig3_maldi/Fig3_full_workflow.html`
  Overview of the Fig. 3 analysis workflow, including representative manuscript-style panels.
- `reproducibility/fig3_maldi/Fig3_spatial_metabolomics_methods.html`
  Methods-focused companion document for the Fig. 3 analysis.
- `reproducibility/fig3_maldi/README.md`
  Bundle-specific provenance notes, file manifest, and reproduction requirements.
- `reproducibility/fig3_maldi/scripts/run_fig3_pipeline.R`
  Pipeline entry point for rebuilding the curated Fig. 3 workflow.

## Repository contents

- `reproducibility/fig3_maldi/`
  Curated Fig. 3 analysis bundle prepared for manuscript support and reproducibility.
- `script/`
  Historical analysis scripts from the working project.
- `work/`
  Intermediate files from the original project workspace.
- `pbp/`
  Processed pseudobulk-style input matrices used by the analysis.
- `output/`
  Original workspace outputs.
- `reference/`
  Reference materials retained from the original project workspace.

## Notes

- The cleaned scripts preserve the original analysis logic as closely as possible rather than redesigning the workflow.
- The small-molecule Fig. 3 workflow combines a G6P-based macroscopic exclusion mask with a separate PCA-derived inclusion mask.
- Large processed matrices and derived mask objects are intentionally excluded from version control and should be deposited separately and linked from this repository.
