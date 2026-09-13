# Review status — 2026-09-13

## User guide and installation update

The top-level README now documents setup and a four-objective Pertuzumab
Quick start, user-supplied VH/VL inputs, settings and outputs. The Sapiens-only
installation check and troubleshooting details are in `docs/development.md`.
The README follows the PROTAC-TS user-guide structure; validation history is kept
in this status document.
The full native dependency and external-resource instructions are in
`docs/installation.md`. `requirements.txt` provides core dependencies;
`requirements-full.txt` adds Tm and structure-prediction packages. The original
environment snapshot is retained for provenance. This documentation update
does not change the search code, reward functions or example YAML settings.

Validation was performed in a fresh virtual environment on macOS arm64 with
Python 3.12.4, PyTorch 2.5.1 and the packages in `requirements.txt`:

- Dependency installation succeeded and `python -m pip check` found no conflicts.
- `python -m tests.check_official_oasis` passed.
- `python -m unittest tests.test_reward_integration -v` passed all four tests.
- An additional synthetic pipeline check loaded the real ChemTSv3 1.0.0 MCTS
  and the official OASis reward with the fixture DB. Only mutation proposals
  were replaced in memory with fixed synthetic children. Calling
  `generate(max_generations=2)`, `plot(save_only=True)` and `analyze()` exited
  successfully. After process exit, its CSV was 352 bytes with two data rows;
  configuration, log and plot files were also present.

The synthetic output check used OASis alone and did not perform model inference.
The Sapiens-only example was then tested separately with real Sapiens and
ANARCII inference, changing only its output directory to a temporary path:

- The official Sapiens VH/VL/tokenizer assets totaled about 4.6 MB and were
  downloaded into a temporary cache.
- An initial run exposed a pre-existing `PYTHONPATH` pointing to another
  application's Python packages. This let pip mistakenly satisfy the ANARCII
  `msgpack` dependency outside the new environment. The dependency was installed
  inside the environment and the installation guides now clear `PYTHONPATH`
  before pip installation and validation.
- The corrected run exited successfully in 7.123 seconds, excluding the initial
  model download. Both chains were numbered successfully, with no alignment
  failure messages. All 32 proposed substitutions were outside Kabat CDRs.
- The resulting CSV was 760 bytes with two distinct non-parental sequences;
  normalized Sapiens scores were approximately 0.10555 and 0.10558. Each had
  one framework mutation and unchanged CDR sequences.
- All core dependency pins and PyTorch 2.5.1 were checked again with
  `PYTHONPATH` cleared. `pip check` and all four integration tests passed.

The real OASis DB, AbLang2/Tm and ABodyBuilder2 inference have not been tested
together in a full multi-objective run. The Linux full-environment recipe has
not been executed from a clean environment.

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

The ChemTSv3 integration tests were not executed during the initial OASis
update; they subsequently passed during the user-guide update described above.
The five-parent comparison against the real OASis DB has not been rerun here.
No production jobs were changed or launched.

## Remaining review items

- The May review reported that the standard ChemTSv3 CSV output remained
  empty despite reward updates. The synthetic pipeline now saves nonempty
  CSV output, but the original issue has not been reproduced or resolved
  with real model inference.
- Full multi-objective generation requires the external DB and model assets.
  API/scorer checks alone do not validate ABodyBuilder2/Tm inference or a
  complete GPU search.
- Core dependency installation is now checked on macOS arm64 / Python 3.12.4.
  The full Linux environment, extension license and public redistribution of
  the trained Tm model remain open review items.
