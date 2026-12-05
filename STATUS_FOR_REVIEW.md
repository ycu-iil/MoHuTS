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
| Proposal numbering | AbNumber with ANARCI, Kabat | Same backend and numbering (`use_anarcii: false`) |
| Same VH/VL pair reached by another path | Retain the path and backpropagate its cached reward | Same policy (`avoid_duplicates: false`) |
| Ties between visited children | Sample from exact maxima | [ResearchUCT](policy/research_uct.py) uses exact maxima |

The earlier public example at `6699057` pruned repeated keys, enabled ANARCII
and used the ChemTSv3 tie tolerance of 1e-12. The main YAML now selects the
study settings.
The study and public engines have different implementations. A fixed seed
alone does not guarantee the same trajectory. Structure refinement can
change scores and consume random draws also used by the search.

A successful Kabat alignment is required for framework-only proposals. The
existing public transition catches alignment errors and continues without a CDR
mask for that chain. Inspect the run log for `AbChain alignment failed` before
interpreting a run as CDR-preserving.

## Reward provenance

The May ChemTSv3 port was recorded at `b9e745c`. The September update
adapted the official OASis reward wrapper from the frozen five-case campaign
to the public package imports. The archived study scorer had SHA-256
`4c5351e83f44afa205bed538282d3812a5b2c739f661e9c24bcea479602195c2`.
With the v1 database, the eligible subject counts are 225 for H and 154 for L,
and the 10% threshold requires 23 and 16 subject hits respectively. As in
BioPhi v1, eligible subjects from `Corcoran_2016` count in the denominator
and are excluded from peptide hits.

The public scorer retains the study identity calculation and omits the
separate reporting method. The OASis-only comparison and four-objective
runs use the same paired identity. The [README](README.md#detailed-workflow)
lists the four scores in CSV order.

## Recorded checks

- **Four objective columns, December 6.** The stored component scores
  for 75,000 full-reward records produced identical totals through the
  frozen research, December 5 and four-column implementations. The maximum
  absolute difference from the archived CSV was `1.11e-16`. For 75,000
  OASis-only records the combined score equalled the stored identity.
  The synthetic SQLite test covers the inclusive 10% boundary, subject
  eligibility, repeated windows and pooling of both chains. These checks
  used saved scores and a fixture database. They did not rerun the full
  database or structure prediction. A two-record OASis-only CLI run using
  the fixture database verified the eight CSV headers and row lengths.

- **Study search compatibility, December 5.** We compared the frozen research
  engine and this example on five antibodies and five study seeds each.
  Both used real Sapiens proposals and stored rewards keyed by the VH/VL pair
  within each run. With independent seeded draws, the engines agreed for all
  1,064 comparable pairs. In 24 runs a new pair lacked a stored reward before
  reaching 100. The original CSV order diverged by the third pair in every run.
  In a separate check, we inferred possible expansion and exact-tie draws
  from the original order and replayed their indices in the public engine.
  Both engines then matched all 2,500 archived positions and each other's
  backpropagation statistics. This conditional check cannot establish which
  random draws or duplicate visits actually occurred. We did not rerun
  structure prediction or query the full OASis database for this check.

- **November 7, Linux CPU.** Revisions `9d15ed7` and `cbf2108` were compared
  with real Sapiens, the v1 OASis database, AbLang2/Tm and ABodyBuilder2, using
  the supplied Pertuzumab input and seed 1729. All five sequences, their order
  and all non-time numeric fields matched. In the older revision, an external
  harness restored logging after the ImmuneBuilder import. Revision `cbf2108`
  restored logging in the program and wrote the CSV through the standard CLI.
- **Structure and output compatibility.** Four archived Eculizumab structures
  yielded identical CDR scores through the original and refactored
  framework-alignment code. Regression tests cover unequal loop lengths,
  AGGRESCAN window boundaries, Tm calibration, loading the reward through
  ChemTSv3, and the four study columns.
- **Earlier CLI comparison with fixed inputs.** Two earlier revisions were
  exercised with seed 1729, a synthetic OASis database, real Sapiens and Tm
  inference, and the same archived ABodyBuilder2 structure for each VH/VL key.
  Five candidates matched in order and all non-time fields agreed.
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
