# Antibody optimization with ChemTSv3

This repository extends [ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3)
for antibody humanization and developability optimization. Starting from paired
heavy-chain (VH) and light-chain (VL) sequences, Sapiens proposes substitutions
and Monte Carlo tree search explores candidates using OASis humanness, predicted
melting temperature (Tm), CDR structural similarity and an AGGRESCAN-based score.

## How to set up

### Requirements

The installation below targets Linux with Conda or Mamba and Python 3.11.

| Component | Version | Purpose |
| --- | --- | --- |
| ChemTSv3 | 1.0.0 | Monte Carlo tree search |
| PyTorch | 2.5.1 | Model inference |
| Sapiens | 1.1.0 | Mutation proposals |
| AbNumber / ANARCII | 0.4.4 / 2.0.6 | Antibody numbering |
| AbLang2 / LightGBM | 0.2.1 / 4.6.0 | Tm prediction |
| ImmuneBuilder | 1.2 | ABodyBuilder2 structures for CDR-RMSD |

### Installation

Clone the repository and install the dependencies from its root directory:

```bash
git clone https://github.com/ycu-iil/chemtsv3-antibody-port-review.git
cd chemtsv3-antibody-port-review
conda create -n chemtsv3-antibody-full -c conda-forge -c bioconda \
  python=3.11 pip openmm=8.5.1 pdbfixer anarci hmmer
conda activate chemtsv3-antibody-full
unset PYTHONPATH
python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r requirements-full.txt
python -m pip check
```

This installs the CPU build of PyTorch. For Linux CUDA, replace that command
with a matching 2.5.1 build from the
[PyTorch instructions](https://pytorch.org/get-started/previous-versions/#v251).
See the [installation guide](docs/installation.md) for dependency and model setup.

The full Linux installation and four-objective run have not yet been validated
end to end. Completed checks are recorded in [validation status](STATUS_FOR_REVIEW.md).

## Quick start

### 1. Prepare the database and models

Download and decompress the OASis v1 database from the
[official archive](https://zenodo.org/records/5164685). Allow approximately
**22 GB** for the uncompressed database, plus space for downloads, models and
results. Follow the [model preparation guide](docs/installation.md#3-prepare-model-assets)
for the pretrained weights and included Tm predictor.

```bash
export OASIS_DB_PATH=/absolute/path/to/OASis_9mers_v1.db
```

### 2. Run the Pertuzumab example

With the environment activated, run from the repository root:

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_ab2_cdr_5gen.yaml
```

The [example configuration](config/humanize_pertuzumab_ab2_cdr_5gen.yaml) uses the
included [parental VH/VL sequences](sandbox/start_parental_pertuzumab.fa) and all
four objectives. `max_generations: 5` sets a budget of five newly evaluated
unique candidate sequences in one short search.

Results are saved in a timestamped directory beneath
`generation_results/test_official_oasis_tm_cdr_aggrescan_pertuzumab/`.
See [outputs](#outputs) for the saved files.

## Detailed workflow

### 1. Prepare your antibody sequences

Create `sandbox/my_antibody.fa` with **two FASTA records: VH first, VL second**.
Use uppercase one-letter amino-acid codes and variable-domain sequences without
gaps or constant regions. Chain assignment follows record order.

### 2. Prepare a configuration

Copy the example configuration:

```bash
cp config/humanize_pertuzumab_ab2_cdr_5gen.yaml config/my_antibody.yaml
```

- Set `root` to `sandbox/my_antibody.fa`.
- Set `reward_args.start_mouse_vh` and `reward_args.start_mouse_vl` to the same
  parental VH/VL sequences. These define the CDR-RMSD reference and aggregation
  baseline.
- Set `output_dir` and `reward_args.ab2_out_dir` for your experiment, and adjust
  `max_generations` to the desired search budget.

Sapiens proposes substitutions outside Kabat CDRs. CDR exclusion requires
successful antibody numbering; check for numbering errors as described in
[troubleshooting](docs/development.md#troubleshooting).
The example combines four normalized scores using the following weights:

| Objective | Weight | A higher score indicates |
| --- | ---: | --- |
| OASis paired relaxed identity | 0.4 | More human-like 9-residue windows across VH and VL |
| Predicted Tm | 0.2 | Higher predicted melting temperature |
| CDR-RMSD | 0.1 | Smaller CDR backbone deviation after framework alignment to the parent |
| AGGRESCAN-based score | 0.3 | Lower VH aggregation propensity relative to the parent, with a penalty for worsening the VH/VL pair |

```text
reward = OASis^0.4 × Tm_score^0.2 × CDR_score^0.1 × aggregation_score^0.3
```

OASis uses a 10% human-subject prevalence threshold and pools window counts
across both chains to calculate identity on a 0–1 scale. Sapiens supplies
mutation proposals; its score is not an additional reward in this configuration.

### 3. Run your configuration

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation -c config/my_antibody.yaml
```

## Settings

| YAML option | Purpose |
| --- | --- |
| `root` | Input VH/VL FASTA path |
| `output_dir` | Parent directory for timestamped run directories |
| `max_generations` | Budget of newly evaluated unique sequences |
| `seed` | Random seed; unset in the example |
| `transition_args.top_k` | Maximum mutation positions per chain; `16` in the example |
| `transition_args.mutate_chains` | Chains to mutate: `[H, L]`, `[H]` or `[L]` |
| `reward_class` | `HumannessRewardOfficialOASis01` for official OASis identity |
| `reward_args.oasis_db` | Database path; supplied through `${OASIS_DB_PATH}` |
| `reward_args.oasis_min_fraction_subjects` | OASis prevalence threshold; `0.10` for relaxed identity |
| `reward_args.tm_model_path` | Path to the trained Tm predictor |
| `reward_args.w_*` | Nonnegative objective weights, normalized to sum to one |
| `reward_args.start_mouse_vh` / `start_mouse_vl` | Parental reference sequences |
| `reward_args.cdr_rmsd_max` | CDR-RMSD scale in Å; `5.0` in the example |
| `policy_args.c` / `best_rate` | UCT exploration coefficient / mixture of best and average reward; `0.01` / `0.5` |
| `generator_args.n_eval_width` | Candidates evaluated per expansion; `1` in the example |

See the [example YAML](config/humanize_pertuzumab_ab2_cdr_5gen.yaml) for all settings.

## Outputs

Each run directory contains a configuration copy (`config.yaml`), logs (`*.log`),
sequence and score tables (`*.csv`), and reward plots (`*.png`). The CSV's `key`
column contains the VH/VL pair as `VH|VL`; `reward` contains the combined score.
The four objective columns contain normalized scores, including the Tm and
CDR-RMSD columns.

Check the log and CSV records before increasing the search budget. For known
output issues and error messages, see [troubleshooting](docs/development.md#troubleshooting).

## Citation

Please cite [ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3#how-to-cite)
and the methods used:
[BioPhi/Sapiens/OASis](https://github.com/Merck/BioPhi),
[AbLang2](https://github.com/oxpig/AbLang2#citation),
[ImmuneBuilder/ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder#citing-this-work)
and [AGGRESCAN](https://doi.org/10.1186/1471-2105-8-65).

## License

The extension's code license and redistribution terms for the included Tm model
remain to be confirmed; see [LICENSE_NOTES.md](LICENSE_NOTES.md).
External software, databases and pretrained weights retain their respective licenses.

## Contact

Use [GitHub Issues](https://github.com/ycu-iil/chemtsv3-antibody-port-review/issues)
for questions and bug reports. Include the configuration, software versions and
error output needed to reproduce the problem.
