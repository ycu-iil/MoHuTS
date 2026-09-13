# Development and troubleshooting

These optional checks help diagnose installation and integration issues.
For antibody optimization with all four objectives, follow the
[README Quick start](../README.md#quick-start).

## Core environment

If you already installed the full environment, use it for the checks below.
Otherwise, the following smaller environment supports the tests and the
Sapiens-only check. It does not include the Tm and structure-prediction packages.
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

## Sapiens-only installation check

The [smoke configuration](../config/humanize_pertuzumab_smoke.yaml) uses Sapiens
to propose mutations and score candidates. OASis, Tm, CDR-RMSD and aggregation
rewards are disabled, so the OASis database, Tm predictor and ABodyBuilder2
weights are not needed. Sapiens retrieves its pretrained weights on first use,
which requires network access.

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_smoke.yaml
```

The configuration sets `max_generations: 2`. All proposed children are eligible
for evaluation (`n_eval_width: .inf`), and the non-batched search stops after two
newly evaluated unique sequences. Results are written to a timestamped directory
under `generation_results/smoke_pertuzumab/`.

The validation run took about 7 seconds after downloading the Sapiens weights
and saved two distinct non-parental sequences, with successful VH/VL numbering
and unchanged CDR sequences. Check the log for numbering failures and the CSV
for data rows. This check exercises Sapiens inference, numbering and result
writing; it does not validate the four-objective workflow.

Keep OASis disabled in this diagnostic configuration. Its legacy reward class
uses a different OASis metric; use the main example's
`HumannessRewardOfficialOASis01` for official OASis identity.

## OASis and ChemTSv3 integration tests

Run the SQLite fixture checks with standard Python, without an external database
or model weights:

```bash
python -m tests.check_official_oasis
```

After installing the core dependencies, test class loading and reward evaluation
through ChemTSv3 using a synthetic OASis database:

```bash
python -m unittest tests.test_reward_integration -v
```

See [validation status and provenance](../STATUS_FOR_REVIEW.md) for recorded
results and the remaining full-workflow validation work.

## Additional settings and output details

The example keeps `transition_args.humanize_enable: false`,
`reward_args.ab2_enable: true` and
`generator_args.discard_unneeded_states: false`.
The optional initial humanization step requires additional setup described in
[the installation guide](installation.md#3-prepare-model-assets).

`generator_args.logging_interval: 1` can help inspect short diagnostic runs.
`generator_args.save_on_completion` requests checkpoint saving and is disabled
by default. `reward_args.ab2_out_dir` is the structural output directory when
the model-saving hook is invoked. PDB export is not guaranteed for every candidate.

The CSV starts with `order`, `time`, `key` and `reward`. The active component
columns in the main example are `_oasis_01`, `_tm_01`, `_cdr_rmsd_01` and
`_aggrescan_na4vss_pair_01`; disabled objectives may also have zero-valued columns.
Tm and CDR columns contain normalized scores, not raw temperatures or RMSDs.

Record the Git commit, environment, input FASTA, configuration and external
model/database versions with the results. A random seed alone does not establish
equivalence across software versions.

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| Antibody class cannot be imported | Run from the repository root, activate the intended environment, complete the README installation, and check `python -m pip show chemtsv3` reports 1.0.0 |
| `OASis database not found` | Set `OASIS_DB_PATH` to a readable, uncompressed `OASis_9mers_v1.db` |
| Tm model missing or cannot be loaded | Check `tm_model_path`, the included predictor file and the AbLang2/LightGBM dependencies; see [model preparation](installation.md#3-prepare-model-assets) |
| ABodyBuilder2/CDR-RMSD initialization fails | Check ANARCI/HMMER, OpenMM, pdbfixer, weights and parental references; the official wrapper stops when requested objectives fail to initialize |
| `AbChain alignment failed` | Check VH/VL order, variable-domain sequences and AbNumber/ANARCII. The current transition continues without CDR exclusion on numbering failure; reject such a run if CDR preservation is required |
| Empty CSV | Wait for process exit, inspect errors, and set `logging_interval: 1` inside `generator_args` for a short rerun. This is a diagnostic setting, not a confirmed fix for the historical issue |

The historical empty-CSV report for full multi-objective inference has not been
reproduced or resolved. Synthetic and Sapiens checks saved nonempty CSVs, but do
not establish that the original full-workflow issue is fixed. See
[validation status](../STATUS_FOR_REVIEW.md) for the available evidence.
