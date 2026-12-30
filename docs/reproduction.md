# Reproducing the MoHuTS study

Start in the repository root and complete [installation and model setup](installation.md).
First run the [five-pair example](../README.md#usage) to check the environment.
The example uses the same scoring and search settings as the study with a
smaller budget and no fixed seed.

## Inputs and seeds

Each configuration below runs one full-reward search for the indicated
parent. The YAML sets the first seed. For runs 2–5, copy the YAML and
replace only its top-level `seed` with the corresponding integer.
The order of records in each FASTA is VH, then VL.

| Antibody | Parent | Run 1 | Run 2 | Run 3 | Run 4 | Run 5 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| [Certolizumab](../config/study/certolizumab.yaml) | [FASTA](../sandbox/start_parental_certolizumab.fa) | 1777652079 | 2026091205 | 2026091210 | 2026091215 | 2026091220 |
| [Pertuzumab](../config/study/pertuzumab.yaml) | [FASTA](../sandbox/start_parental_pertuzumab.fa) | 1778352755 | 2026091203 | 2026091208 | 2026091213 | 2026091218 |
| [Bevacizumab](../config/study/bevacizumab.yaml) | [FASTA](../sandbox/start_parental_bevacizumab.fa) | 1778308048 | 2026091202 | 2026091207 | 2026091212 | 2026091217 |
| [Omalizumab](../config/study/omalizumab.yaml) | [FASTA](../sandbox/start_parental_omalizumab.fa) | 1778306206 | 2026091201 | 2026091206 | 2026091211 | 2026091216 |
| [Eculizumab](../config/study/eculizumab.yaml) | [FASTA](../sandbox/start_parental_eculizumab.fa) | 1778388286 | 2026091204 | 2026091209 | 2026091214 | 2026091219 |

For example, to run the first Pertuzumab search with `OASIS_DB_PATH` set:

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation -c config/study/pertuzumab.yaml
```

Each search ends after 3,000 distinct VH/VL pairs. A repeated pair can occur
on another path. ChemTSv3 reuses its reward and updates that path without
adding a second CSV row. Keep the configuration and log from each timestamped
directory under `generation_results/study/<antibody>/`.

## Search and scoring

The study uses [Sapiens proposals](../transition/sapiens_mutation.py) and
[ResearchUCT](../policy/research_uct.py). Both chains are eligible.
Kabat CDR positions are excluded during proposal using ANARCI.
Check for `AbChain alignment failed` in the log and console output.
A numbering failure can leave a chain without CDR protection.
See [troubleshooting](development.md#troubleshooting).

[MoHuTSReward](../reward/mohuts_reward.py) combines four scores in the
order used in Methods §2.5. Each CSV row includes the pair, its reward
and the following components.

| Component | CSV column | Weight |
| --- | --- | ---: |
| [OASis humanness](../reward/official_oasis.py) | `_oasis_01` | 0.4 |
| [Predicted thermal stability](../reward/tm_reward.py) | `_tm_01` | 0.2 |
| [CDR structural preservation](../reward/cdr_rmsd.py) | `_cdr_rmsd_01` | 0.1 |
| [Aggregation propensity](../reward/aggregation.py) | `_aggrescan_na4vss_pair_01` | 0.3 |

The reward is the weighted geometric mean. Tm uses a sigmoid with midpoint
68.9 °C and scale 30 °C from [the calibration file](../reward/tm_mu_sigma.json).
The CDR and aggregation scores use the parent specified by the FASTA anchor.

For the OASis-only comparison, keep the same inputs and seeds in a copy
of the configuration. Use a separate output directory. Set `w_oasis` to
1, the other three weights to 0 and `ab2_enable` to `false`. The three
disabled columns contain zeros. Any subsequent four-component evaluation
of those pairs is a separate analysis.

## Checking a run

- Check that the CSV has 3,000 distinct keys per completed study run.
  The five-pair example should have five. Use the `order` column for
  generation order. Sorting by reward changes the order.
- Save the commit, seed, environment versions, database version and model
  files used. Verify the four weights and output headers before comparing runs.
- A fixed seed alone does not guarantee identical candidates in the same
  order. Structure refinement can change scores and random draws, which
  can affect subsequent selections. Compare stored scores separately from
  fresh model predictions.
- An archived replay that reuses scores and sampled choices checks the
  search implementation under those inputs. It cannot establish that a
  new installation reproduces an entire search from the seed alone.
