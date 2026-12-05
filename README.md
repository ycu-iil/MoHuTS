# MoHuTS: Model-Guided Multi-Objective Tree Search for Antibody Humanization

MoHuTS (Multi-objective Humanization Tree Search) extends
[ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3)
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
| AbNumber | 0.4.4 | Kabat numbering via ANARCI and HMMER in the study configuration |
| AbLang2 / LightGBM | 0.2.1 / 4.6.0 | Tm prediction |
| ImmuneBuilder | 1.2 | ABodyBuilder2 structures for CDR-RMSD |

### Installation

Clone the repository and install the dependencies from its root directory:

```bash
git clone https://github.com/ycu-iil/MoHuTS.git
cd MoHuTS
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

A five-candidate Pertuzumab run with all four objectives was validated on Linux CPU
at revision `cbf2108`. See [validation and study scope](STATUS_FOR_REVIEW.md).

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
See [outputs](#outputs) for the saved files. The study used five independent
3,000-pair searches per case and reward condition. The example uses the study search rules with a shorter budget and no fixed seed. See the
[comparison with the study runs](STATUS_FOR_REVIEW.md#relationship-to-the-study).

### 3. Follow one search step

1. Load the parent VH/VL pair from FASTA. Select a leaf using
   [ResearchUCT](policy/research_uct.py). Unvisited children have priority.
   For visited children the score is `0.5 × mean + 0.5 × best + 0.01 × sqrt(ln(parent visits) / visits)`.
   Only exact maxima enter the tie draw.
2. At expansion, [Sapiens](transition/biophi_mutation.py) proposes substitutions
   outside the current chain's Kabat CDRs, up to 16 per chain. Sample one child
   uniformly. A previously unvisited leaf can be evaluated directly.
3. For a new pair, compute the four scores below and write one CSV row.
   Keep alternate paths to the same pair. Reuse its recorded reward without
   counting it again toward the budget.
4. Backpropagate the reward along the selected path, updating visit counts,
   totals and maxima. Repeat until the unique-pair budget is reached.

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

The study starts directly from the parental pair. When updating an older
configuration, select `BioPhiMutationTransition` and replace `humanize_enable`
with `allow_cdr_mutations` under `transition_args`. The two options have
different meanings. Initial humanization is no longer performed.

- `allow_cdr_mutations: false` (default, paper) excludes Kabat CDR positions
  before ranking substitutions.
- `allow_cdr_mutations: true` includes those positions in the same ranking.
  This can change the proposed pairs and the subsequent search path.

Use unquoted YAML booleans. Both modes retain the configured CDR-RMSD weight.

The study checked unchanged residues at parental Kabat CDR positions.
Independent numbering of a candidate can shift the extracted loop boundaries.
CDR exclusion during expansion requires
successful antibody numbering; check for numbering errors as described in
[troubleshooting](docs/development.md#troubleshooting).
The four components in Methods §2.5 map directly to the following CSV columns.

| Component | Weight | CSV column | Calculation |
| --- | ---: | --- | --- |
| OASis humanness | 0.4 | `_oasis_01` | Fraction of VH and VL 9-residue windows meeting the 10% subject threshold, pooled across both chains. [OASis scorer](reward/official_oasis.py) |
| Predicted thermal stability | 0.2 | `_tm_01` | AbLang2/LightGBM predicted Tm, transformed to a 0–1 score. [Tm scorer](reward/tm_reward.py) |
| CDR structural preservation | 0.1 | `_cdr_rmsd_01` | Mean matched-loop backbone RMSD after joint VH/VL framework alignment, transformed to a 0–1 score. [CDR scorer](reward/cdr_rmsd.py) |
| Aggregation propensity | 0.3 | `_aggrescan_na4vss_pair_01` | Parent-relative heavy-chain improvement multiplied by a penalty for worsening paired aggregation. [AGGRESCAN scorer](reward/aggregation.py) |

```text
reward = OASis^0.4 × Tm_score^0.2 × CDR_score^0.1 × aggregation_score^0.3
```

[Sapiens](transition/biophi_mutation.py) proposes substitutions.
ChemTSv3 calls [HumannessRewardOfficialOASis01](reward/mohuts_reward.py).
This class initializes the four scorers, defines the CSV column order and
multiplies the weighted scores.

For the OASis-only comparison in the paper, use the same scorer and database.
Set `w_oasis` to 1, set `w_tm`, `w_cdr_rmsd` and `w_aggrescan` to 0, and set
`ab2_enable` to `false`. The other three score columns then contain zeros.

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
| `seed` | Random seed, unset in the example. Fresh structure refinement can change scores and search order. |
| `transition_args.allow_cdr_mutations` | Include Kabat CDR positions in proposals. The study uses `false`. |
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
The eight CSV columns are `order`, `time`, `key`, `reward`, `_oasis_01`, `_tm_01`,
`_cdr_rmsd_01` and `_aggrescan_na4vss_pair_01`. The last four are normalized scores.
Archived study files contain additional columns. Select the eight columns by name
in this order before reusing an archived four-objective table in ChemTSv3.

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

See [LICENSE_NOTES.md](LICENSE_NOTES.md) for the current distribution notes,
including those for the supplied Tm model.
External software, databases and pretrained weights retain their respective licenses.

## Contact

Use [GitHub Issues](https://github.com/ycu-iil/MoHuTS/issues)
for questions and bug reports. Include the configuration, software versions and
error output needed to reproduce the problem.
