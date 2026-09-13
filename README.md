# ChemTSv3 antibody port review

抗体拡張部分の内部レビュー用リポジトリです。2026年5月5日のChemTSv3移植構成を保ち、9月13日にOASis評価と報酬の重みを現在の計算条件に合わせて更新しました。

This package extends **ChemTSv3 1.0.0** with antibody-specific Node, Transition
and Reward classes. It retains the May port's execution structure; the
production server's separate execution framework and run scheduler are not
bundled here. This is an internal review package, not yet a fully reproducible
public release.

## Current review configuration

Use [config/humanize_pertuzumab_ab2_cdr_5gen.yaml](config/humanize_pertuzumab_ab2_cdr_5gen.yaml).
It runs **five generations for code review**, not five independent runs.

| Reward component | May configuration | Updated configuration |
| --- | ---: | ---: |
| Sapiens | 0.35 | 0.0 |
| OASis | 0.25 | 0.4 |
| Predicted Tm | 0.15 | 0.2 |
| CDR-RMSD | 0.15 | 0.1 |
| AGGRESCAN | 0.10 | 0.3 |

The components are combined by a weighted geometric product. Rosetta,
Humatch, TAP, LAP and MHC rewards are disabled. **Sapiens still generates
mutation proposals** even though its reward weight is zero.

The updated reward class is
[`HumannessRewardOfficialOASis01`](reward/official_oasis_reward.py).
It inherits the May port's other objective functions and replaces the OASis
component with [`OfficialOASisScorer`](reward/official_oasis.py):

- Use the OASis v1 database and overlapping 9-residue peptide windows.
- For each peptide, count distinct eligible human subjects separately for
  heavy and light chains.
- Treat a peptide as human when its subject prevalence is **at least 10%**
  (the relaxed threshold).
- Pool the human-window counts across both chains and divide by the total
  number of windows. This paired identity is on a 0–1 scale.

The reward uses this **identity**, not the former peptide-based percentile
approximation. The scorer follows the BioPhi reference's chain eligibility
and excluded-study conventions. Its optional therapeutic-antibody percentile
method is for reporting only. Legacy helpers remain for compatibility;
the main configuration does not call them.

Initialization also checks that enabled objectives have not silently changed
their configured weights and that the CDR-RMSD reference initialized when
requested. A failed check stops initialization.

## Connection to ChemTSv3

ChemTSv3 loads `AntibodyNode`, `HumanizeThenMutate` and the reward class by
the class names in YAML. The transition returns antibody children through
`next_nodes()`. The installed ChemTSv3 package supplies `MCTS` and `UCT`, so
`generator/` and `policy/` copies are not required in this repository.

The main configuration retains `top_k: 16` for each chain,
`humanize_enable: false`, `n_eval_width: 1`, `n_eval_iters: 1`, and
`UCT(c=0.01, best_rate=0.5)`. Candidate sampling and UCT tie selection use the
existing ChemTSv3 implementation. The May Sapiens-only
[smoke configuration](config/humanize_pertuzumab_smoke.yaml) is retained as a
separate diagnostic; it disables OASis and evaluates all proposed children.

## Running the review example

Create a `.venv` with the dependencies recorded in
[`requirements_current_venv.txt`](requirements_current_venv.txt), including
`chemtsv3==1.0.0`. This file is the May environment snapshot, not a portable
installer for every OS; it includes a CPU-specific PyTorch build. Obtain the
ABodyBuilder2, Sapiens and AbLang2 model weights through their packages and
provide the external OASis database. Then, from the repository root:

```bash
export OASIS_DB_PATH=/path/to/OASis_9mers_v1.db
bash run_chemtsv3_safe.sh config/humanize_pertuzumab_ab2_cdr_5gen.yaml
```

The launcher and the ChemTSv3 pin are unchanged. The self-trained Tm model
[`transition/ablang2_tm_lgbm.pkl`](transition/ablang2_tm_lgbm.pkl) is included
for internal review. Its public redistribution remains subject to review of
the training-data and model terms. The OASis DB, external weights, binaries,
generated sequences and structural intermediates are not included.

## Validation

Run the SQLite fixture checks without third-party dependencies:

```bash
python -m tests.check_official_oasis
```

With the port dependencies installed, check loading and reward evaluation
through the real ChemTSv3 API (OASis only; no model inference):

```bash
python -m unittest tests.test_reward_integration -v
```

This integration test is provided for review but was not run for the September
13 update; see the validation limitations in the status document below.

For comparison against BioPhi on five parental antibodies, additionally
install BioPhi and its numbering dependencies, and supply a directory with
`start_parental_{case}.fa` for omalizumab, bevacizumab, pertuzumab, eculizumab
and certolizumab:

```bash
python -m tests.check_official_oasis --oasis-db "$OASIS_DB_PATH" --fasta-root /path/to/parental_fastas
```

See [STATUS_FOR_REVIEW.md](STATUS_FOR_REVIEW.md) for validation scope,
source provenance and remaining review items.
