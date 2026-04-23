# Data Notes

This bundle does not duplicate the large processed matrices already present in the main project tree.

Instead, `file_manifest.csv` records the exact files required for Fig. 3 reproduction and where they currently live in this workspace.

## Minimum processed inputs to deposit

- `pbp/glycogen_pbp.csv`
- `work/Glc/macroscopic_mask.rds`
- `work/smlip_PC/smlip_with_mask.csv`
- `pbp/smlip_tic.csv`
- `work/smlip_PC/macroscopic_mask.rds`
- `work/smlip_name_map.csv`

## Optional upstream inputs for fuller provenance

- `pbp/glycans_pbp.csv`
- `pbp/smlip_pbp.csv`
- any earlier exploratory or intermediate objects you want to preserve

## Why not duplicate the files here?

The processed matrices are large, and this bundle is intended to document and organize the workflow first. For final deposition, the files in the manifest should live in a separate archive or data deposit, with this repository serving as the code-and-documentation companion.
