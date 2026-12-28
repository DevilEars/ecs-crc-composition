# Deviations from locked rules

Every change made after a rule, threshold or criterion was locked in `config.yaml`. See the
pre-locking protocol in `AGENTS.md`. Newest last.

| Date | Change | Reason | Seen before the change | Changes a reported result? |
|---|---|---|---|---|
| 2026-12-28 | None. The compartment classification rule locked on 2026-12-27 (`epithelial_min_share` 0.5, `non_epithelial_max_share` 0.2, `min_detection` 0.005, `min_agree` 2) failed on contact with the data and has **not** been replaced or retuned. Step 1 is reported descriptively instead, and no classification is carried into step 2. | The rule assigns a gene to a compartment by that compartment's share of the gene's counts. That share depends on the cell mixture of each dataset, which the rule does not model: in normal tissue, epithelial cells are 6.5 % of cells in GSE132465, 11.8 % in GSE144735 and 56.2 % in GSE178341. Eight of nineteen genes therefore classify inconsistently across datasets, and the inconsistency tracks the mixture rather than the biology. Retuning the thresholds against the observed data would be fitting the rule to the result it is meant to test. | Nothing: the rule was locked before any expression value in this repository was read. The failure was seen after. | No result is withdrawn, because the rule produced no reported classification. Its failure is reported as a failure. |
