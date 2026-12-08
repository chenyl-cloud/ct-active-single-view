# Result-table schema

The teaching and held-out evaluation directories use tab-separated files with a header row. Fractions are recorded on the 0–1 scale. Rates in the reports are percentages and differences between rates use percentage points. A blank or `NA` entry denotes a missing or undefined value, depending on the table. Angles are in degrees. Wall-clock durations are in seconds and peak resident memory is in KiB. [Teaching tables](../results/G2-001/evaluation) · [Held-out tables](../results/G3-001/evaluation)

| File | Observation unit | Key fields |
|---|---|---|
| `metrics.tsv` | Start stratum, offset, and policy | Counts and class denominators, coverage, exposure and fallback counts, class error rates, balanced error rate (BER), and whole-disc means |
| `whole-disc.tsv` | One disc–start–offset–policy replay | Selected angle and row index, supplemental exposure count, reference hole count, match list, true positives, missed holes, false positives, and recall |
| `paired-bootstrap.tsv` | One policy contrast, endpoint, and condition | Estimate `delta`, percentile limits `q025` and `q975`, and counts of defined and undefined draws |
| `offset-pairs.tsv` | One non-nominal replay paired with its nominal condition | Both angles, angle and decision changes, and offset-minus-nominal differences in errors and recall |
| `offset-effects.tsv` | One policy and offset | Counts of angle changes and changes in missed holes or false positives, with paired intervals for the differences |
| `proposal-coverage.tsv` | One disc and start | Reference holes and the maximum set covered by initial candidates before a supplemental view |
| `strata.tsv` | Policy and offset within a binary feature stratum | The same outcome families as `metrics.tsv` |
| `summary.json`, `thresholds.json` | Study summary or scoring parameter set | Nominal and offset summaries, bootstrap settings, and calibration parameters |

The condition `start=all` combines the three starts within each disc before disc-level averaging. The fixed top-ranked candidate is evaluated for the conditional endpoint. The whole-disc endpoint uses all proposed regions and counts every enclosed reference hole. The `common_` columns use the shared subset on which all policies make a decision. The `native_` columns use the coverage of the named policy. The `abstain_error_` columns count abstentions as wrong. [Endpoint definitions](protocol.md#evaluation) · [Scoring rules](../g2/scoring-rules.md)
