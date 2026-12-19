# InSimulo v1.0 cohort results

Run from the review archive root with Python 3.9 or later. Only the standard library is used. No network access, engine or individual records are needed.

~~~sh
python analysis/cohorts/reproduce.py --out cohort-results
~~~

Omit `--out` for a read-only check. If running the analysis folder separately, supply `--table path/to/Table-S2-paired-errors.csv`. The default is the archive's `Supplement/Table-S2-paired-errors.csv`, located relative to this script. A failed check exits nonzero.

## What the check covers

- `inputs/aggregates.json` contains selected full-precision aggregate statistics from the completed cohort analysis. It is the calculation input. The script verifies its digest after normalising line endings. `extract.py` documents the projection, including the original summary's SHA-256. It is optional and accepts only the exact full scoring summary, which is outside this distribution. The scorer's primary slot is a schema label. The statistics alone cannot establish the identity of the executable that produced the predictions.
- `Table-S2-reconstructed.csv` gives 42 comparisons for 14 outcome and cohort combinations. Verification joins by task, measure and comparator, rejects missing or duplicate keys and checks all 21 columns. Method labels, display names and inclusion decisions are mapped from the supplement. Model and reference mean absolute errors (MAEs), their difference and its interval are compared at five decimals. Bias and its limits use absolute tolerance 1e-11. Counts, thresholds, flags and text are checked exactly. The reconstructed file retains numerical precision and may differ in row order.
- `Figure-4.csv` contains the numbers in panels A through D, in display order, with units and denominators. `Section-3.4.txt` gives the text results. The script checks all 90 displayed values, cycling caption counts, comparison directions and section summaries against the manuscript. `inputs/manuscript-values.txt` is a transcription for regression checks only. Its first 18 lines give panel, model MAE, reference MAE, difference, lower limit and upper limit. The remaining lines give the section's numerical claims in compact form. No artwork is generated.

Bias is the mean predicted change minus the mean observed change. Paired MAE difference is model minus reference on matched observations. Differences are computed before rounding. For example, 11.72617 minus 37.90168 gives about -26.18 beats/min even though the displayed MAEs are 11.73 and 37.90. The script checks differences against the paired estimates and recalculates the endpoint decision using the absolute bias limit and any MAE limit. This decision concerns the model endpoint, independent of the comparator. The unverified tilt approximation remains excluded from inference.

The rerun starts after individual predictions and observations have been scored. Absolute errors cannot be recovered from group means alone. Matched MAEs and participant bootstrap limits are stored statistics. The script checks the bootstrap settings and denominators and reconstructs the survey intervals from the reported standard errors and critical value. It cannot refit models, replay participant resampling, recover sampling weights or reconstruct original eligibility. These previously examined datasets are descriptive comparisons.

## Denominators and evidence limits

The following traces use Supplementary Methods sections 6 and 7, the scorer and comparator definitions. Scorer line numbers refer to the source with SHA-256 `256f0923840ef3220e0a17328673e51be10cd71e74dda8213a2f95d669a05d50`.

**Oral glucose.** The scorer (lines 1013-1066 and 1190-1225) takes precomputed Boolean `stratum_a_eligible` and `stratum_b_eligible` flags. It selects the recorded draw time and retains finite observations and predictions in each comparison. The two combined domains contain 322 and 1,691 people. The design contains 1,691 records, 15 strata and 30 primary sampling units. The reported weight is WTSOG2YR. Taylor intervals use 15 degrees of freedom. The age and BMI bands carried by the scorer do not define either flag. The supplement describes A as a subset of B and B as adults without diabetes. The observed domain and design counts are consistent with nesting, but the upstream exclusions and exact membership cannot be independently confirmed here. The 322 count alone cannot identify a selection rule.

**Cycling.** The scorer (lines 1248-1319 and 1355-1418) joins tests and stages, skips stage indices below one, takes `is_complete_3min_stage` and `in_primary_submax_le_240w` from the supplied stages, then requires finite paired results for each endpoint. Participant clusters receive equal weight after averaging within each cluster. The code falls back to test identity if no cluster is supplied. The aggregate does not establish how often this happened or how the initial 157 clusters were chosen.

| Completed work | Eligible stages | Missing model | Missing observed HR / oxygen | Paired HR / oxygen | People HR / oxygen |
|---|---:|---:|---:|---:|---:|
| Through 240 W | 758 | 0 | 0 / 5 | 758 / 753 | 157 / 156 |
| Full range | 1,169 | 5 | 0 / 6 | 1,164 / 1,158 | 157 / 156 |

The aggregate also reports eight incomplete work stages. This accounts for 1,177 work stages before the completion filter. The supplement's 1,334 total would require a further 157 records, consistent with one baseline per cluster. The summary cannot verify their type or count independently. The scorer labels five complete stages as beyond 400 W, but its counter tests prediction status rather than wattage. The five missing predictions are verified. Their cause and the exact power boundaries depend on upstream metadata. The two reference calculations share a heart rate reserve conversion. Their performance should be interpreted as comparisons of these implementations.

**Posture.** The scorer (lines 853-874 and 914-934) groups manoeuvres by record, suppresses observations flagged for quality exclusion and requires finite paired values. Ten clusters contribute to each window. Early rapid-tilt heart rate has 19 usable manoeuvres of 20, with one observation unavailable. The other seven posture endpoints have 20 of 20. The aggregate does not resolve the cause of the missing observation.

Posture and cycling use 2,000 paired participant resamples. The early pressure difference of +0.42 mmHg has a 95% interval from -2.56 to +3.22. Both rapid-tilt pressure intervals include zero. In cycling, the reference calculations have smaller oxygen uptake MAEs, while InSimulo has smaller heart rate MAEs. In both glucose groups carrying forward baseline has the lowest MAE.
