# MoHuTS manuscript data

These UTF-8 CSV files accompany the 28 December 2026 manuscript and Supporting Information for *MoHuTS: Developability-Aware Antibody Humanization Using Multi-Objective Tree Search*. The files retain the numerical precision of the source data. The manuscript rounds displayed values.

| Figure or table | Data | Rows |
| --- | --- | ---: |
| Fig. 3F–G, Figs. S2–S6 | [Reported VH/VL pairs, substitutions and ranks](sequences/reported_sequences.csv) | 70 |
| Figs. 2–3, 5–6, Tables S1 and S3 | [Candidate scores in generation order](search_results/candidates.csv) | 150,000 |
| Figs. 2 and 3A–E | [Trajectory means and 5th–95th percentiles](figure_data/fig2_3_trajectories.csv) | 27,000 |
| Fig. 4 | [AbLang-2 PCA coordinates](figure_data/fig4_pca_coordinates.csv) | 75,020 |
| Fig. 5 | [Top-five component means and ranges](figure_data/fig5_top5_components.csv) | 20 |
| Fig. 6 | [Final 200 candidates, mean per run](figure_data/fig6_final200_per_run.csv) | 50 |
| Table 1 | [Humanness by group](table_data/table1_humanness.csv) | 30 |
| Table S1 | [Means and sample standard deviations across runs](table_data/table_s1_final200.csv) | 10 |
| Table S3, Figs. 2–3 and 5 | [Reference scores, pooled Top1–Top5 and their means](table_data/table_s3_scores.csv) | 50 |
| Table S2 | [PDB IDs, chains and interfaces](structures/templates.csv) | 5 |
| Table S2 | [Individual Rosetta runs](rosetta/runs.csv) | 135 |
| Fig. 7 and Table S2 | [Rosetta medians and parent-relative differences](rosetta/summary.csv) | 45 |

## Matching records

- Each `case` identifies an antibody. In Figs. 2, 4 and 5, panels A–E correspond to certolizumab (TNF-α), pertuzumab (HER2), bevacizumab (VEGF-A), omalizumab (IgE) and eculizumab (C5), respectively.
- Use `case` and `design_id` to match labeled sequences. `Experimental` denotes the experimentally validated humanized reference. In each case, D1 and Top1 label the same pair, giving 65 distinct pairs across 70 labels.
- Use `case` and `pair_id` to trace a reported candidate across runs. The same exact VH/VL pair keeps its ID across conditions within a case. Only reported sequences appear in the sequence file. References have no search ID, rank or median search reward.
- For Fig. 4, join generated points to `full_reward` rows on `case`, `run` and `generation_order`. Each case has its own PCA axes fitted to 15,000 records. Four references per case were projected onto those axes and have blank run and generation fields.

## Scores and summaries

Each condition has five runs of 3,000 unique pairs per case, with matched seeds across conditions. The integrated reward is the weighted geometric mean of OASis (0.4), normalized predicted Tm (0.2), CDR preservation (0.1) and aggregation score (0.3). Higher scores are favorable. The `oasis_only` searches optimized OASis alone. Their integrated rewards were calculated retrospectively. Substitutions are relative to the parental VH and VL.

**Figs. 2–3.** Each point averages the five run means over the last 200 candidates, using all available candidates at the start. Percentiles pool the candidates in those windows. The two figures share the certolizumab reward series.

**Table 1.** The two candidate groups average the top 5 or top 300 records per run, giving 25 or 1,500 records per case. Framework identity is a percentage. Framework identity and AbNatiV average the two chains.

**Figs. 3, 5, 7 and Tables S2–S3.** Top1–Top5 rank distinct pairs by median integrated reward across the full-reward runs in which each appeared. Each top-five pair occurred once. Fig. 5 error bars span the five component values for each metric. Table S3 supplies the four reference lines.

**Fig. 6 and Table S1.** Each run contributes its mean for candidates 2,801–3,000. Table S1 reports the mean and sample standard deviation of the five run means.

**Fig. 7 and Table S2.** Each summary uses three Rosetta runs. `delta_dG_REU` is the median dG minus the parental median for that case, in Rosetta energy units. Buried interface area is in Å² and shape complementarity is dimensionless. Table S2 includes three runs with disulfide distance warnings, all replicate 2 (pertuzumab Experimental, pertuzumab Hu-mAb and eculizumab Experimental).

See the [data license](LICENSE) and [preferred citation](../CITATION.cff).
