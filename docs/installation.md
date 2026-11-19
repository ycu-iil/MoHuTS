# Full environment and external resources

Use this guide for the
[multi-objective example](../config/humanize_pertuzumab_ab2_cdr_5gen.yaml).
It expands the setup instructions in the [README](../README.md#how-to-set-up).
The November 7 validation used a fresh Linux CPU environment and the real
four-objective pipeline. The tested scope and later regression checks are
recorded in the [validation notes](../STATUS_FOR_REVIEW.md).

## 1. Create a separate environment

This example targets Linux with Conda or Mamba. Start from the repository root.
If a Python virtual environment is active, first run `deactivate`.
Install native dependencies before pip packages:

```bash
conda create -n chemtsv3-antibody-full -c conda-forge -c bioconda \
  python=3.11 pip openmm=8.5.1 pdbfixer anarci hmmer
conda activate chemtsv3-antibody-full
unset PYTHONPATH
python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r requirements-full.txt
python -m pip check
```

For CUDA, replace the PyTorch command with a compatible 2.5.1 build from
[PyTorch](https://pytorch.org/get-started/previous-versions/#v251).
ANARCI, HMMER and pdbfixer versions are resolved by Conda in this example;
save `conda env export` and `python -m pip freeze` with each run.
This is an installation recipe, not a cross-platform lockfile.

[ImmuneBuilder](https://github.com/oxpig/ImmuneBuilder#install) requires ANARCI
for numbering and OpenMM/pdbfixer for refinement. These are additional to
ANARCII, which the extension uses for mutation numbering. Installing
`ImmuneBuilder` with pip alone does not provide the full native toolchain.

Check the additional modules and HMMER command:

```bash
python -c "import anarci, openmm, pdbfixer, ImmuneBuilder, ablang2, lightgbm"
command -v hmmscan
```

These checks confirm imports and command availability, not model prediction.
Run the active environment's `python -m chemtsv3.cli.generation` as in the
README. The legacy `run_chemtsv3_safe.sh` launcher always selects a local
`.venv` and should not be used to select this Conda environment.

## 2. Obtain the OASis v1 database

Download `OASis_9mers_v1.db.gz` from the
[official OASis archive](https://zenodo.org/records/5164685), following its
usage terms, and decompress it outside the Git repository. The
[BioPhi instructions](https://github.com/Merck/BioPhi#1-download-oasis-database)
report approximately **22 GB uncompressed**; allow additional space for the
download, model weights and run outputs.

```bash
gunzip /absolute/path/to/OASis_9mers_v1.db.gz
export OASIS_DB_PATH=/absolute/path/to/OASis_9mers_v1.db
test -r "$OASIS_DB_PATH"
```

The example requires this SQLite database format. A compressed `.gz`, an
unrelated OAS download or an empty SQLite file is not a substitute.
OASis identity is computed directly by this extension; a BioPhi web server
is not required.

## 3. Prepare model assets

| Asset | How it is supplied |
| --- | --- |
| Sapiens | The [Sapiens package](https://github.com/Merck/Sapiens) retrieves pretrained weights on first use |
| ANARCII numbering models | Included in the [ANARCII package](https://github.com/oxpig/ANARCII) |
| AbLang2 paired weights | Retrieved by the [AbLang2 package](https://github.com/oxpig/AbLang2) when first initialized |
| ABodyBuilder2 weights | Retrieved using the [ImmuneBuilder package](https://github.com/oxpig/ImmuneBuilder) and its official download mechanism |
| Trained Tm predictor | Included at [`transition/ablang2_tm_lgbm.pkl`](../transition/ablang2_tm_lgbm.pkl); see [distribution status](../LICENSE_NOTES.md) |
| Score calibration | Included in [`reward/tm_mu_sigma.json`](../reward/tm_mu_sigma.json) and [`reward/sapiens_mu_sigma.json`](../reward/sapiens_mu_sigma.json) |

Allow network access on first use when a package needs to retrieve weights.
For offline compute nodes, prepare assets with the same package versions
and documented cache locations before starting a search. Replacing the Tm
predictor also requires checking its expected AbLang2 features and calibration.

The example uses `humanize_enable: false`. Enabling the optional
initial humanization step additionally requires the
[BioPhi CLI](https://github.com/Merck/BioPhi#2-install-biophi-using-conda) and a
valid `OASIS_DB_PATH`, even if the OASis reward weight is zero. That path has not
been validated here and is not part of the Quick start. AGGRESCAN is implemented locally;
the example does not require Rosetta, Humatch or NetMHCIIpan executables.

## 4. Run the example

With the full environment active, from the repository root:

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_ab2_cdr_5gen.yaml
```

Results are written beneath
`generation_results/test_official_oasis_tm_cdr_aggrescan_pertuzumab/`.
Check initialization messages, candidate records and the CSV before increasing
the budget. See [outputs](../README.md#outputs) and
[troubleshooting](development.md#troubleshooting).
