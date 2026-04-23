# Spatial Metabolomics Fig. 3 Reproducibility

This repository organizes the spatial metabolomics analysis used for Fig. 3 of the G6PC1 zonal knockout manuscript.

The curated deposition-oriented bundle lives in `reproducibility/fig3_maldi/`. The rest of the repository preserves the historical project workspace that the cleaned bundle was derived from.

## Start here

- `reproducibility/fig3_maldi/Fig3_full_workflow.html`
  Readable end-to-end workflow overview with embedded manuscript-style preview panels.
- `reproducibility/fig3_maldi/Fig3_spatial_metabolomics_methods.html`
  Short manuscript-facing methods companion.
- `reproducibility/fig3_maldi/README.md`
  Provenance notes, file manifest, and reproduction requirements.
- `reproducibility/fig3_maldi/scripts/run_fig3_pipeline.R`
  One-command rebuild of the curated Fig. 3 workflow.

## What is in this repository

- `reproducibility/fig3_maldi/`
  Cleaned Fig. 3 bundle intended for sharing, interpretation, and reruns.
- `script/`
  Original historical analysis scripts from the working project.
- `work/`
  Existing project intermediates from the original workspace.
- `pbp/`
  Processed pseudobulk-style input matrices used by the analysis.
- `output/`
  Existing outputs from the original workspace.
- `reference/`
  Reference materials retained from the original project workspace.

## Notes for readers

- The cleaned scripts preserve the original analysis logic as closely as possible rather than redesigning the pipeline.
- The small-molecule Fig. 3 workflow combines a G6P-based macroscopic exclusion mask with a separate PCA-derived inclusion mask.
- The full workflow HTML is the easiest collaborator-facing entry point; the methods HTML is the easiest manuscript-facing entry point.
- Large processed matrices and derived mask objects are intentionally excluded from version control and should be deposited separately, then linked from this repository.
