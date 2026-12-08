# Reproducing the teaching-set results

Follow the [teaching workflow](../../docs/reproduction.md#teaching-experiment). Check the 15 disc–start conditions, 42 candidates, and 675 replays. The exposure total is 324 added rows, with one row per supplemental replay. The other 351 replays use only their initial blocks. Check selection order against the transaction ledger and read trace.

Compare by disc, start, offset, and policy. The nominal common-coverage top-ranked reference has no negative denominator, so the corresponding BER is undefined. Compare decision counts, whole-disc matching, paired intervals, and thresholds with the reference tables. Runtime and resource columns depend on the environment.

[Scoring rules](../../g2/scoring-rules.md) · [Per-replay results](evaluation/whole-disc.tsv) · [Metrics](evaluation/metrics.tsv) · [Frozen configuration](../../config/frozen-method.json)
