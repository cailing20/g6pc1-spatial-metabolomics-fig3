# Data Notes

This repository does not duplicate the large processed matrices already present in the main project workspace.

Instead, `file_manifest.csv` records the files required to reproduce the Fig. 3 MALDI-ToF analyses and where they were located in the original workspace.

## Minimum processed inputs

- `pbp/glycogen_pbp.csv`
- `work/Glc/macroscopic_mask.rds`
- `work/smlip_PC/smlip_with_mask.csv`
- `pbp/smlip_tic.csv`
- `work/smlip_PC/macroscopic_mask.rds`
- `work/smlip_name_map.csv`

## Optional upstream inputs

- `pbp/glycans_pbp.csv`
- `pbp/smlip_pbp.csv`
- additional exploratory or intermediate objects, if broader provenance is desired

## Deposition note

The processed matrices are large and are best handled as a separate data deposit or archive, with this repository serving as the code and documentation companion for the Fig. 3 analysis.
