# ChemTSv3 antibody port review

Internal review package for a ChemTSv3 antibody humanization / developability optimization extension.

This is not yet a fully reproducible public release.

## Main review points

1. Is this implementation natural as a ChemTSv3 v3 extension?
2. Are Node / Transition / Reward responsibilities separated appropriately?
3. Are imports and YAML configs consistent with ChemTSv3 conventions?
4. Are there remaining debug prints, local paths, or unnecessary files before public release?
5. Why does the standard ChemTSv3 CSV output remain 0 bytes?
6. How should the self-trained Tm model be handled before public release?

## Main config

config/humanize_pertuzumab_ab2_cdr_5gen.yaml

## Confirmed components

- Sapiens
- OASis
- Tm / AbLang2 / LightGBM
- AGGRESCAN
- ABodyBuilder2 / CDR-RMSD

Rosetta is disabled in the main config:

w_rosetta: 0.0

## External resources

OASis DB is not included. Set:

export OASIS_DB_PATH=/path/to/OASis_9mers_v1.db

ABodyBuilder2 / AbLang2 external weights are not included and should be obtained through the official packages.

## Included model

The self-trained Tm model is included for internal review:

transition/ablang2_tm_lgbm.pkl

Public release of this model will be decided after confirming the training data source and redistribution conditions.
