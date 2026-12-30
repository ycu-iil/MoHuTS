# Development and troubleshooting

These optional checks help diagnose installation and integration issues.
See the [README](../README.md#usage) for the four-objective example.

## Core environment

If you already installed the full environment, use it for the checks below.
Otherwise, the following smaller environment supports the tests below.
It omits the Tm and structure-prediction packages.
Core installation and these checks were verified on macOS arm64 with
Python 3.12.4 and PyTorch 2.5.1.

From the repository root, create a dedicated environment with Python 3.11 or 3.12:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
unset PYTHONPATH
python -m pip install --upgrade pip
```

Use `python3.11` in the creation command if that is your installed version.
Clearing `PYTHONPATH` prevents packages from another Python installation from
being mistaken for dependencies installed in this environment.

Install PyTorch for your platform. On macOS:

```bash
python -m pip install torch==2.5.1
```

On Linux CPU, use
`python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu`.
For Linux CUDA, select a matching 2.5.1 build from the
[PyTorch instructions](https://pytorch.org/get-started/previous-versions/#v251).
Then install the core dependencies:

```bash
python -m pip install -r requirements.txt
python -m pip check
```

## OASis and ChemTSv3 integration tests

Run the SQLite fixture checks with standard Python, without an external database
or model weights:

```bash
python -m tests.check_official_oasis
```

After installing the core dependencies, test class loading and reward evaluation
through ChemTSv3 using a synthetic OASis database:

```bash
python -m unittest discover -v
```

## Migrating older configurations

For new configurations use `SapiensMutationTransition` and `MoHuTSReward`.
ChemTSv3 can still load the former names `BioPhiMutationTransition` and
`HumannessRewardOfficialOASis01`. Remove the obsolete `humanize_enable` from
`transition_args`. The search starts directly from the parental pair.
The separate option `allow_cdr_mutations` controls whether substitutions can
include Kabat CDR positions. It defaults to `false` and does not affect the
CDR-RMSD weight.

Archived four-objective CSV files contain extra columns. Before reusing one
in ChemTSv3, select the eight columns listed below in the order shown.

## Additional settings and output details

The example sets `reward_args.ab2_enable: true` and
`generator_args.discard_unneeded_states: false`.

`generator_args.logging_interval: 1` can help inspect short diagnostic runs.
`generator_args.save_on_completion` requests checkpoint saving and is disabled
by default. `reward_args.ab2_out_dir` is the structural output directory when
the model-saving hook is invoked. PDB export is not guaranteed for every candidate.

The CSV starts with `order`, `time`, `key` and `reward`. The active component
columns in the main example are `_oasis_01`, `_tm_01`, `_cdr_rmsd_01` and
`_aggrescan_na4vss_pair_01`.
Tm and CDR columns contain normalized scores, not raw temperatures or RMSDs.

Repeating structure refinement can change CDR scores and search order even
with the same random seed.

## Parent input

The [shipped YAML files](../config) use a YAML anchor on `root` and an
alias in `reward_args.parent_fasta`. Keep both when editing a YAML file.
If you build the configuration in Python, set both fields to the same
FASTA path. A YAML parser may expand the alias into two path strings
when it saves a run configuration.

Older files with `start_mouse_vh` and `start_mouse_vl` remain supported.
When migrating, replace both inline sequences with `parent_fasta: *parent`
and add `&parent` before the path on the `root` line. If both forms are
provided, the reward checks them for agreement before loading any model.
Each FASTA must contain exactly two nonempty records in VH, VL order.
Split older multi-pair files into one file per parent. Extra records now
raise an error instead of being silently discarded.

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| Antibody class cannot be imported | Run from the repository root, activate the intended environment, complete the README installation, and check `python -m pip show chemtsv3` reports 1.0.0 |
| `OASis database not found` | Set `OASIS_DB_PATH` to a readable, uncompressed `OASis_9mers_v1.db` |
| Tm model missing or cannot be loaded | Check `tm_model_path`, the included predictor file and the AbLang2/LightGBM dependencies; see [model preparation](installation.md#3-prepare-model-assets) |
| Missing Tm calibration file | Restore [tm_mu_sigma.json](../reward/tm_mu_sigma.json). Tm scoring requires this file to preserve the study calibration. |
| ABodyBuilder2/CDR-RMSD initialization fails | Check ANARCI/HMMER, OpenMM, pdbfixer, weights and parental references; the official wrapper stops when requested objectives fail to initialize |
| `AbChain alignment failed` | Check VH/VL order, variable-domain sequences and AbNumber with ANARCI/HMMER. The current transition continues without CDR exclusion on numbering failure; reject such a run if CDR preservation is required |
| Plotting fails on a headless machine | Set `MPLBACKEND=Agg` before running ChemTSv3 to save plots without a display |
| Empty CSV | Let the process exit and check the log for errors. |
