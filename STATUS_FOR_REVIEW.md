# Validation and study scope

## Relationship to the study

The main Pertuzumab YAML illustrates the four-component reward described in
Methods §2.5. It uses the study's OASis threshold, score transformations,
weights, Sapiens proposal limit and modified UCT parameters. The paper reports
five independent searches of 3,000 distinct VH/VL pairs per antibody case. This
repository contains a short example using ChemTSv3 1.0.0.

| Setting | Archived study runs | Four-objective example |
| --- | --- | --- |
| Input and budget | Five antibody cases, five seeds per case, 3,000 distinct pairs per search | One Pertuzumab input, five distinct pairs, seed unset |
| Proposal numbering | AbNumber with the ANARCI backend described in Methods §2.2 | AbNumber with ANARCII enabled |
| Same VH/VL pair reached by another path | Keep the new path and backpropagate its cached reward | `avoid_duplicates: true` prunes the repeated key at expansion |
| Ties between visited children | Sample from exact maxima | ChemTSv3 treats scores within its tie tolerance of `1e-12` as tied |

The two duplicate policies can assign different visit counts to a branch even
when both searches evaluate the same set of unique sequences. Changing only
`max_generations` and `seed` is insufficient to replay a published trajectory.

A successful Kabat alignment is required for framework-only proposals. The
existing public transition catches alignment errors and continues without a CDR
mask for that chain. Inspect the run log for `AbChain alignment failed` before
interpreting a run as CDR-preserving.

## Reward provenance

The May ChemTSv3 port was recorded at `b9e745c`. The September update
adapted the official OASis reward wrapper from the frozen five-case campaign
to the public package imports. The scorer's source SHA-256 is
`4c5351e83f44afa205bed538282d3812a5b2c739f661e9c24bcea479602195c2`.
With the v1 database, the eligible subject counts are 225 for H and 154 for L,
and the 10% threshold requires 23 and 16 subject hits respectively. As in
BioPhi v1, eligible subjects from `Corcoran_2016` count in the denominator
and are excluded from peptide hits.
The historical `HumannessReward01` class implements a different OASis metric.
The study example explicitly selects `HumannessRewardOfficialOASis01`.

The OASis-only ablation uses OASis as the search reward. The Sapiens-only
smoke YAML in this repository is an installation diagnostic. The six optional
reward columns in the four-objective CSV have weight zero. Their values do not
contribute to the integrated score. The per-component modules and the order of
the four terms are listed in the [README](README.md#detailed-workflow).

## Recorded checks

- **November 7, Linux CPU.** Revisions `9d15ed7` and `cbf2108` were compared
  with real Sapiens, the v1 OASis database, AbLang2/Tm and ABodyBuilder2, using
  the supplied Pertuzumab input and seed 1729. All five sequences, their order
  and all non-time numeric fields matched. In the older revision, an external
  harness restored logging after the ImmuneBuilder import. Revision `cbf2108`
  restored logging in the program and wrote the CSV through the standard CLI.
- **Reward refactor, numerical replay.** The four stored component values from
  each of the 75,000 full-reward evaluations (25 searches) were passed through
  the original and refactored aggregation code. The two implementations agreed
  exactly throughout. The maximum difference from the archived total reward
  was `1.11e-16` for both versions. This check uses stored component scores.
- **Structure and output compatibility.** Four archived Eculizumab structures
  yielded identical CDR scores through the original and refactored
  framework-alignment code. Regression tests cover unequal loop lengths,
  AGGRESCAN window boundaries, Tm calibration, loading the reward through
  ChemTSv3, and the column order of nine- and ten-component CSVs.
- **CLI comparison with fixed inputs.** The Sapiens-only smoke test reproduced
  both records from the previous revision. The four-objective CLI was also
  exercised with seed 1729, a synthetic OASis database, real Sapiens and Tm
  inference, and the same archived ABodyBuilder2 structure for each VH/VL key
  in both revisions. The two runs produced the same five candidates in order.
  All 14 headers and every non-time CSV field matched.
- **CLI comparison with fresh structure prediction.** On macOS CPU, both revisions
  were also run with the same seed (1729), real ABodyBuilder2/OpenMM refinement,
  and the synthetic OASis database. The first three sequences matched in order.
  The last two sequences in each run differed. On the three common sequences,
  OASis, Tm and aggregation scores matched exactly. The maximum absolute
  difference was 0.00180 for the CDR score and 0.000121 for the total reward.
  Repeating the entire five-candidate run on the original revision also changed
  the last two sequences relative to its first run. The second original run
  and the refactored run produced the same five sequences in the same order.
  Even for the same sequence, fresh refinement can yield small differences
  in the CDR score and hence in the total reward.

The OASis fixture checks and unit tests can be run from the repository root.

```bash
python -m tests.check_official_oasis
python -m unittest discover -v
```

Distribution notes for the bundled Tm predictor are in
[LICENSE_NOTES.md](LICENSE_NOTES.md).
