# Reproducing the held-out results

Follow the [held-out workflow](../../docs/reproduction.md#held-out-experiment) with the verified official archive. The benchmark configuration uses the teaching thresholds shown in this repository. Commit the selected supplemental angles, verify the resulting zero- or one-view replays, and seal the predictions before decoding the reference masks.

Check 63 disc–start conditions, 205 candidates, 181 reference holes, and 2,835 replays. Compare one-to-one matches, zero-candidate denominators, nominal and offset results, and paired bootstrap intervals. Runtime, timestamps, and trace locations depend on the environment. The historical scoring seal links to the original study outputs.

[Metrics](evaluation/metrics.tsv) · [Per-replay results](evaluation/whole-disc.tsv) · [Score seal](score-seal.json) · [Historical run manifest](SHA256SUMS)
