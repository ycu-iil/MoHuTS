# ChemTSv3 antibody port review

This repository/package is for internal code review before public release.

## Purpose

Please check whether this antibody extension is natural as a ChemTSv3 v3 extension, whether the implementation behaves as intended, and what should be cleaned before public release.

## Confirmed components

- AntibodyNode
- HumanizeThenMutate
- BioPhiMutationTransition
- HumannessReward01
- Sapiens
- OASis
- Tm / AbLang2 / LightGBM
- AGGRESCAN
- ABodyBuilder2 / CDR-RMSD

## Main config

- config/humanize_pertuzumab_ab2_cdr_5gen.yaml

## Rosetta / Humatch

Rosetta and Humatch are not used in the main review config.

- w_rosetta: 0.0
- w_humatch: 0.0

Rosetta-specific arguments and Humatch-specific binary paths were removed from the review config.

## Known issue

Generation finishes and reward values are updated, but the standard ChemTSv3 CSV output remains 0 bytes.

- csv_output: false is not specified.
- logging_interval: 1 and save_on_completion: true did not solve it.

## Included

- Antibody-specific Node / Transition / Reward files
- Example config and FASTA
- Self-trained Tm model:
  - transition/ablang2_tm_lgbm.pkl

The Tm model is included for internal review. We plan to release it with the manuscript after confirming the training data source and redistribution conditions.

## Not included

- OASis DB
- Downloaded external model weights
- HMMER / OpenMM binaries
- .venv
- generation_results
- PDB/CIF intermediate files

## External resources

OASis DB should be specified by:

export OASIS_DB_PATH=/path/to/OASis_9mers_v1.db
