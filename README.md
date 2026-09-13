# Antibody optimization with ChemTSv3

This repository extends [ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3)
for antibody humanization and developability optimization. Starting from paired
heavy-chain (VH) and light-chain (VL) sequences, it uses Sapiens to propose
single-residue substitutions and Monte Carlo tree search to explore candidates.

- **Input:** one VH/VL pair in FASTA format.
- **Output:** candidate sequences, combined rewards and individual objective scores.
- **Objectives:** OASis humanness, predicted melting temperature (Tm), CDR structural
  similarity and an AGGRESCAN-based aggregation score.

Start with the Sapiens-only example below. The multi-objective example requires
additional models and the external OASis database. See
[validation](#validation-and-current-limitations) for the scope of the available
checks and [license](#license) for distribution status.

## How to set up

### Requirements

Use **Python 3.11 or 3.12** and **ChemTSv3 1.0.0** in a dedicated environment.
Core installation, API checks and the Sapiens-only example were verified on
macOS arm64 with Python 3.12.4. The full structure-prediction setup is described
for Linux but has not yet been validated from a clean environment. Windows has
not been validated.

| Component | Version | Used for |
| --- | --- | --- |
| ChemTSv3 | 1.0.0 | MCTS, UCT and result logging |
| PyTorch | 2.5.1 | Neural-network inference |
| Sapiens | 1.1.0 | Mutation proposals and the Sapiens-only example |
| AbNumber / ANARCII | 0.4.4 / 2.0.6 | Antibody numbering for mutation proposals |
| AbLang2 / LightGBM | 0.2.1 / 4.6.0 | Tm prediction; multi-objective example only |
| ImmuneBuilder | 1.2 | ABodyBuilder2 structures; multi-objective example only |

Core dependencies are listed in [requirements.txt](requirements.txt).
The original [requirements_current_venv.txt](requirements_current_venv.txt) is an
environment snapshot, including a Linux CPU-specific PyTorch build; use the
instructions here for a new installation.

### Installation: Sapiens-only example

Clone the repository and run subsequent commands from its root directory:

```bash
git clone https://github.com/ycu-iil/chemtsv3-antibody-port-review.git
cd chemtsv3-antibody-port-review
python3.11 -m venv .venv
source .venv/bin/activate
unset PYTHONPATH
python -m pip install --upgrade pip
```

If using Python 3.12, replace `python3.11` with `python3.12` in the environment
creation command.
Clearing `PYTHONPATH` prevents packages from another Python installation from
being mistaken for dependencies installed in this environment.

Install PyTorch for your platform. For **Linux CPU**:

```bash
python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
```

For **macOS**, use `python -m pip install torch==2.5.1`. For Linux CUDA, select
a matching 2.5.1 build from the
[PyTorch instructions](https://pytorch.org/get-started/previous-versions/#v251).
Then install the remaining dependencies:

```bash
python -m pip install -r requirements.txt
python -m pip check
```

Sapiens downloads its model weights on first use, so initial execution requires
network access. The full BioPhi application is not needed for the supplied
configurations, which use `humanize_enable: false`.

For the multi-objective example, follow the separate
[full environment and external resources guide](docs/installation.md).

## Quick start

### 1. Run the Sapiens-only example

The included [FASTA](sandbox/start_parental_pertuzumab.fa) contains the parental
VH/VL pair used in the Pertuzumab example. The
[Sapiens-only configuration](config/humanize_pertuzumab_smoke.yaml) disables
OASis, Tm, structure prediction and the aggregation reward. It does not need
the OASis DB, the Tm predictor or ABodyBuilder2 weights.

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_smoke.yaml
```

This example sets `max_generations: 2`. All proposed children are eligible for
evaluation (`n_eval_width: .inf`), but this non-batched search stops after two
newly evaluated unique sequences. It is an installation check, not the
multi-objective search described below.

On the validation Mac, this example took about 7 seconds after the initial
Sapiens download and saved two candidate sequences. Runtime depends on hardware
and cached assets.

### 2. Inspect the results

Each execution creates a timestamped directory beneath
`generation_results/smoke_pertuzumab/`. After the process exits, inspect its log
and CSV. A successful check should produce candidate sequences and numeric
rewards. See [outputs](#outputs) and [troubleshooting](#troubleshooting), including
the historical empty-CSV issue.

### 3. Run the multi-objective example

After completing the [full setup](docs/installation.md), activate that environment
and specify the **uncompressed** OASis v1 database:

```bash
export OASIS_DB_PATH=/absolute/path/to/OASis_9mers_v1.db
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_ab2_cdr_5gen.yaml
```

The [configuration](config/humanize_pertuzumab_ab2_cdr_5gen.yaml) sets a budget of
five newly evaluated unique sequences, with one candidate evaluated per expansion.
This is one short search, **not five independent runs**. Structure inference
makes it more expensive than the Sapiens-only check; a runtime benchmark for
this port has not yet been established.

## Detailed workflow

### 1. Prepare your antibody sequences

Provide **exactly two FASTA records: VH first, VL second**, using uppercase
one-letter amino-acid codes. Use variable-domain sequences without gaps or
constant regions. Chains are assigned by record order rather than header names.
Use the supplied [FASTA](sandbox/start_parental_pertuzumab.fa) as the format example.

Save your input as `sandbox/my_antibody.fa`, then copy a configuration:

```bash
cp config/humanize_pertuzumab_ab2_cdr_5gen.yaml config/my_antibody.yaml
```

In the copied YAML:

- Change `root` to `sandbox/my_antibody.fa`.
- Replace `reward_args.start_mouse_vh` and `reward_args.start_mouse_vl` with your
  parental sequences. Despite their historical names, these fields define the
  CDR-RMSD reference and aggregation-score baseline. Leaving the Pertuzumab
  sequences unchanged would use the wrong reference.
- Set distinct `output_dir` and `reward_args.ab2_out_dir` paths for your experiment.

### 2. Choose the search and reward settings

The transition ranks positions by the Sapiens score of the current residue,
excludes positions annotated as Kabat CDRs, and proposes one alternative residue
at each selected position. With `top_k: 16` for both chains, an expansion can
propose up to 32 candidates. See [troubleshooting](#troubleshooting) for the
current behavior when numbering fails.

The multi-objective example uses
[`HumannessRewardOfficialOASis01`](reward/official_oasis_reward.py):

| Objective | Weight | A higher score indicates |
| --- | ---: | --- |
| OASis paired relaxed identity | 0.4 | A larger fraction of human-like 9-residue windows across VH and VL |
| Predicted Tm | 0.2 | Higher predicted melting temperature, mapped to a 0–1 score |
| CDR-RMSD | 0.1 | Smaller CDR backbone deviation after framework alignment to the reference |
| AGGRESCAN-based score | 0.3 | Lower VH aggregation propensity relative to the parent, with a penalty for worsening the VH/VL pair |

The combined reward is a weighted geometric product:

```text
reward = OASis^0.4 × Tm_score^0.2 × CDR_score^0.1 × aggregation_score^0.3
```

OASis counts overlapping 9-residue windows found in at least 10% of eligible
human subjects and pools human-window counts across both chains. This is
**identity on a 0–1 scale**, not a percentile. Keep the official reward class
selected for this metric. The legacy class used by the Sapiens-only example
would use a different OASis metric if its OASis weight were enabled.

Sapiens still proposes mutations when `w_sapiens: 0.0`. Rosetta, Humatch, TAP,
LAP and MHC objectives are disabled in both supplied configurations; their
external tools are not required for these examples. AGGRESCAN scoring is
implemented locally and needs no external executable.

### 3. Run your configuration

From the repository root, with the corresponding environment activated:

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation -c config/my_antibody.yaml
```

Record the Git commit, environment, input FASTA, configuration and external
model/database versions with the results. Set `seed` in YAML for a specified
random seed; a seed alone does not establish equivalence across software versions.

## Settings

| YAML option | Purpose |
| --- | --- |
| `root` | Input FASTA path, relative to the repository root or absolute |
| `output_dir` | Parent directory for timestamped run directories |
| `max_generations` | Budget of newly evaluated unique sequences; `2` or `5` in the supplied examples |
| `seed` | Random seed; unset in the supplied examples |
| `transition_args.top_k` | Maximum candidate mutation positions per chain |
| `transition_args.mutate_chains` | Chains to mutate: `[H, L]`, `[H]` or `[L]` |
| `transition_args.humanize_enable` | `false` starts point mutations immediately; the optional `true` path requires the BioPhi CLI and OASis DB and has not been validated here |
| `reward_class` | Use `HumannessRewardOfficialOASis01` for official OASis identity |
| `reward_args.oasis_db` | Database path; the examples use `${OASIS_DB_PATH}` |
| `reward_args.oasis_min_fraction_subjects` | OASis prevalence threshold; `0.10` is relaxed |
| `reward_args.tm_model_path` | Trained Tm predictor, required when `w_tm > 0` |
| `reward_args.w_*` | Nonnegative component weights; enabled weights are normalized to sum to one |
| `reward_args.start_mouse_vh` / `start_mouse_vl` | Parental reference sequences |
| `reward_args.ab2_enable` | Enable ABodyBuilder2; required for CDR-RMSD |
| `reward_args.ab2_out_dir` | Structural output directory when the model-saving hook is invoked |
| `reward_args.cdr_rmsd_max` | RMSD scale parameter in Å; `5.0` in the example |
| `policy_args.c` / `best_rate` | UCT exploration coefficient / mixture of best and average reward; `0.01` / `0.5` |
| `generator_args.n_eval_width` | Candidates evaluated per expansion; `1` in the multi-objective example |
| `generator_args.discard_unneeded_states` | Keep `false` to retain antibody state |
| `generator_args.logging_interval` | Log-flush interval; use `1` for short diagnostic runs |
| `generator_args.save_on_completion` | Request a checkpoint; disabled by default |

Full examples: [Sapiens only](config/humanize_pertuzumab_smoke.yaml) and
[multi-objective](config/humanize_pertuzumab_ab2_cdr_5gen.yaml).
ChemTSv3 supplies MCTS and UCT; antibody extensions live in [node/](node),
[transition/](transition) and [reward/](reward).

## Outputs

ChemTSv3 1.0.0 creates a timestamped run directory under `output_dir` and is
configured to write:

| File | Contents |
| --- | --- |
| `config.yaml` | Copy of the run configuration |
| `*.log` | Progress and errors; also check terminal output from individual scorers |
| `*.csv` | Sequence keys, rewards and objective scores |
| `*.png` | Reward/objective plots produced by the CLI after generation |
| Checkpoint files | Only when checkpoint saving is requested |

The CSV begins with `order`, `time`, `key` and `reward`; `key` contains `VH|VL`.
The active component columns for the multi-objective example are `_oasis_01`,
`_tm_01`, `_cdr_rmsd_01` and `_aggrescan_na4vss_pair_01`. Disabled objectives may
also have columns containing zero. Tm and CDR columns are **normalized scores**,
not raw temperatures or RMSDs.

Both the Sapiens-only example and a synthetic OASis check produced CSVs with two
data rows, logs, configurations and plots. The historical empty-CSV report for
the full multi-objective port has not been reproduced or resolved: check for a
header and data rows before starting a larger experiment. PDB export is not
guaranteed for every candidate; the primary search output is the
sequence-and-score table.

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| Antibody class cannot be imported | Run from the repository root, activate the intended environment, install `requirements.txt`, and check `python -m pip show chemtsv3` reports 1.0.0 |
| `OASis database not found` | Set `OASIS_DB_PATH` to a readable, uncompressed `OASis_9mers_v1.db` |
| Tm model missing or cannot be loaded | Check `tm_model_path` and the full dependencies; use the Sapiens-only example if the model is unavailable |
| ABodyBuilder2/CDR-RMSD initialization fails | Check ANARCI/HMMER, OpenMM, pdbfixer, weights and parental references; the official wrapper stops when requested objectives fail to initialize |
| `AbChain alignment failed` | Check VH/VL order, variable-domain sequences and AbNumber/ANARCII. The current transition continues without CDR exclusion on numbering failure; reject such a run if CDR preservation is required |
| Empty CSV | Wait for process exit, inspect errors, and set `logging_interval: 1` inside `generator_args` for a short rerun. This is a diagnostic setting, not a confirmed fix for the historical issue |

## Validation and current limitations

Run SQLite fixture checks with standard Python, without an external DB or models:

```bash
python -m tests.check_official_oasis
```

After installing the core dependencies, test class loading and reward evaluation
through ChemTSv3 using a synthetic OASis database:

```bash
python -m unittest tests.test_reward_integration -v
```

The following checks were completed on macOS arm64 / Python 3.12.4 with
`torch==2.5.1` and [requirements.txt](requirements.txt):

| Check | Result |
| --- | --- |
| Installation in a fresh virtual environment and `pip check` | Passed |
| Synthetic SQLite OASis fixture checks | Passed |
| ChemTSv3 API integration tests | 4 tests passed |
| MCTS generation, CSV saving, plotting and analysis with synthetic inputs | Passed; 2 data rows saved |
| Sapiens-only example with actual model inference | Passed; 2 distinct non-parental sequences, successful VH/VL numbering and nonempty CSV |
| Full example with real OASis DB and Tm/ABodyBuilder2 inference | Not run in this validation |

See [validation status and provenance](STATUS_FOR_REVIEW.md) for details.
Full multi-objective inference and result saving remain to be validated together
from a clean installation. These short examples do not reproduce the separate
production framework or its full manuscript experiments.

## Citation

For research using this extension, record the repository URL and commit, and cite
[ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3#how-to-cite)
and the methods used:
[BioPhi/Sapiens/OASis](https://github.com/Merck/BioPhi),
[AbLang2](https://github.com/oxpig/AbLang2#citation),
[ImmuneBuilder/ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder#citing-this-work)
and [AGGRESCAN](https://doi.org/10.1186/1471-2105-8-65).
Publication details for this extension will be added when available.

## License

The extension's code license and redistribution terms for the included trained
Tm model are being finalized. See [LICENSE_NOTES.md](LICENSE_NOTES.md).
External databases, pretrained weights and software retain their respective
licenses and must be obtained from their original providers.

## Contact

Use [GitHub Issues](https://github.com/ycu-iil/chemtsv3-antibody-port-review/issues)
for questions and bug reports. Include the configuration, software versions and
error output needed to reproduce the problem.
