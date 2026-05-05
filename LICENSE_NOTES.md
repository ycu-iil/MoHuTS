# License notes for publication planning

Most software dependencies are MIT/BSD-style and should be listed as dependencies in README/environment.yml, not bundled in this repository.

External DBs, external model weights, and binaries should not be bundled:

- OASis DB: use OASIS_DB_PATH and official download instructions.
- ABodyBuilder2/ImmuneBuilder weights: use official package/Zenodo download mechanism.
- AbLang2 weights: use official package/Zenodo download mechanism.
- HMMER/OpenMM binaries: install via conda/pip.

Self-trained Tm model:

- transition/ablang2_tm_lgbm.pkl is included for internal review only.
- Public release requires checking the training data source and redistribution conditions.
