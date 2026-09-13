# Review status — 2026-09-13

## Scope of this update

The baseline is the May 5 ChemTSv3 antibody port, commit
`b9e745cbda47e76e0a851d111d4a3b0abbd7eb65`.

Updated:

- Added the official OASis paired relaxed identity scorer and a reward subclass.
- Set the main review YAML to the current OASis/Tm/CDR-RMSD/AGGRESCAN
  weights of 0.4/0.2/0.1/0.3 and the OASis subject threshold of 0.10.
- Added objective-initialization guards from the current reward subclass.
- Added scorer regression checks and ChemTSv3 API integration checks.

The May Node/Transition adapters, non-OASis objective implementations,
geometric aggregation, Tm model, launcher, dependency snapshot and
ChemTSv3 MCTS/UCT execution structure are unchanged. The review example
still uses five generations. This updates the scientific scoring settings
within the v3 port; it does not claim to reproduce the production server's
execution framework or its full 3,000-generation experiments.

## Source provenance

The scorer and wrapper were taken from the code frozen for the
`generation_n5_20260912` campaign, also used for the September 5 official
OASis five-case campaign. The scorer was copied unchanged. Only the wrapper's
imports were adapted to the local `reward` package used by ChemTSv3.

| Source | SHA-256 of source file |
| --- | --- |
| `official_oasis.py` | `4c5351e83f44afa205bed538282d3812a5b2c739f661e9c24bcea479602195c2` |
| `official_oasis_reward.py` (before import adaptation) | `41e8749b9fa1853ba090aceb5c57a64730583dd8966a8f71a97b46236b5b4624` |

The scorer uses the OASis v1/BioPhi convention: subjects with at least
10,000 sequences for the relevant chain contribute to its denominator;
`Corcoran_2016` is excluded from peptide hits but retained in that denominator.
With `OASis_9mers_v1.db`, the denominators are H=225 and L=154, giving
minimum relaxed-threshold hit counts of H=23 and L=16.

The old `reward/oasis_fast.py` and `HumannessReward01` OASis path are legacy
compatibility code. Selecting the old reward class with a positive OASis
weight would select the old metric. The main YAML explicitly selects
`HumannessRewardOfficialOASis01` to avoid that ambiguity.

## Validation scope

Completed for this update:

- SQLite fixture checks passed: the inclusive 10% boundary, distinct-subject
  counting, excluded-study hits, heavy/light eligibility, missing peptides,
  invalid sequences and read-only DB access.
- Paired pooling returned 0.8 for H=1/2 and L=3/3 human windows, rather
  than the incorrect chain-average value of 0.75.
- The scorer's bytes match the frozen campaign source. The wrapper matches
  its source after the two package-import changes.
- The parsed main YAML matches the current Pertuzumab reward weights,
  threshold, transition arguments and UCT arguments. All Python files parse,
  and the Git diff passes whitespace checks.

The ChemTSv3 integration tests are supplied in
`tests/test_reward_integration.py` but were **not executed in this update**.
The local environment lacks the required dependencies and had insufficient
disk space to add a validation environment. Automatic approval review rejected
transferring the validation package to the compute server, so that transfer
was not performed. The five-parent comparison against the real OASis DB was
also not rerun here. No production jobs were changed or launched.

## Remaining review items

- The May review reported that the standard ChemTSv3 CSV output remained
  empty despite reward updates. That historical issue is not addressed by
  the OASis update; do not treat the full output pipeline as validated.
- Full multi-objective generation requires the external DB and model assets.
  API/scorer checks alone do not validate ABodyBuilder2/Tm inference or a
  complete GPU search.
- The dependency file remains the May environment snapshot. Packaging for
  a portable clean installation and public redistribution of the trained
  Tm model remain open review items.
