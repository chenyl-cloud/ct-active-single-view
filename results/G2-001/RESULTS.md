# Teaching-set evaluation

The five teaching discs supplied development and calibration data. The nominal common-coverage top-ranked set contained no material-negative cases, so a balanced error rate (BER) was undefined. Whole-disc recall and false positives could be estimated. [Metric definitions](../../docs/results-format.md) · [Teaching metrics](evaluation/metrics.tsv)

## Experimental population

The experiment evaluated three 60° starts, nine localization conditions, and five policies on each teaching disc, giving 675 replays. The 42 initial candidates all admitted both explanations. Reference segmentations labeled 37 cores as holes, two as material, and three as indeterminate. Among the 15 disc–start conditions, six had no candidate, eight had a reference-positive top-ranked candidate, and one had an indeterminate reference. The five policies made a decision on seven of the eight eligible nominal cases. Each nonzero offset had between five and eight common-coverage cases. [Design](../../g2/design.json) · [Proposal coverage](evaluation/proposal-coverage.tsv)

## Nominal localization

Whole-disc recall averages starts within each disc and then averages the four discs with reference holes. False positives are averaged over all five discs. Top-ranked positive error rates are computed within discs and averaged over discs with a positive denominator. The abstention-as-error column uses all eight definite references.

| Policy | Native coverage | Common-coverage false-negative rate | Positive error counting abstentions | Whole-disc recall | False positives per disc |
|---|---:|---:|---:|---:|---:|
| Largest angular gap | 8/8 | 83.33% | 88.89% | 10.21% | 0.07 |
| Tangent | 8/8 | 100.00% | 88.89% | 12.29% | 0.13 |
| Single location | 8/8 | 38.89% | 50.00% | 24.58% | 0.33 |
| Multiple locations | 7/8 | 38.89% | 44.44% | 17.08% | 0.67 |
| No additional view | 8/8 | 72.22% | 77.78% | 10.42% | 0.07 |

Single-location recall exceeded the largest-gap recall by 14.38 percentage points. The descriptive paired 95% bootstrap interval was [1.11, 31.94] percentage points. The false-positive difference was 0.27 per disc, with an interval of [0, 0.80]. One of the 2,000 recall draws contained only the solid disc and was undefined. The common-coverage BER contrast was undefined for all draws. [Paired intervals](evaluation/paired-bootstrap.tsv)

| Disc | Reference holes | Holes covered by proposals | Missed holes with single location | False positives with single location |
|---|---:|---|---|---|
| ta | 8 | 2 / 4 / 3 | 6 / 4 / 8 | 0 / 0 / 1 |
| tb | 12 | 0 / 0 / 0 | 12 / 12 / 12 | 0 / 0 / 0 |
| tc | 10 | 2 / 8 / 1 | 9 / 4 / 10 | 4 / 0 / 0 |
| td | 4 | 3 / 3 / 4 | 3 / 3 / 0 | 0 / 0 / 0 |
| solid_disc | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |

Triples follow the 0°, 90°, and 180° starts. All 12 holes on `tb` remained in the denominator at every start. Recall for the solid disc was undefined and its false-positive count was zero. Matching was evaluated separately for each replay at IoU ≥ 0.20 and checked by a separate dynamic-programming implementation. [Per-replay data](evaluation/whole-disc.tsv)

## Localization offsets and practical limits

For the nine conditions with candidates, eight nonzero offsets yielded 72 matched comparisons per measured policy. The missed-hole and false-positive changes below count only pairs that selected a different angle.

| Policy | Changed view | Fewer / more missed holes | Fewer / more false positives |
|---|---:|---:|---:|
| Largest angular gap | 0/72 | 0 / 0 | 0 / 0 |
| Tangent | 29/72 | 13 / 3 | 7 / 0 |
| Single location | 57/72 | 22 / 20 | 7 / 7 |
| Multiple locations | 58/72 | 23 / 14 | 14 / 0 |

At the 0° start on `td`, the nominal single-location policy selected 120° and missed three holes. The +D/4 major-axis offset selected 75° and missed two holes. The −D/4 offset selected 210° and missed four. All three replays had zero false positives. The eight reference-definite top-ranked candidates were classified as elongated. In the ideal circular-hole negative control, the predicted RMS separation was 0.04332658 at all 19 tested angles. [Offset pairs](evaluation/offset-pairs.tsv) · [Stratified results](evaluation/strata.tsv) · [Finite-model verification](finite-model-audit.json)

## Prespecified teaching case

The 0° start on `ta` was the first eligible case in the prespecified display order. Its hole and material explanations had initial-projection RMS errors of 0.02401 and 0.02199, below the 0.02775 tolerance. The sealed selected angle was 165°. The noise-normalized residuals were 15.494 for the hole and 15.329 for the material hypothesis. Their difference of −0.165 was below the leave-one-disc-out abstention band, so the fixed core was classified as material. The reference was a hole. The same measured projection detected one other reference hole, with seven misses and zero false positives across the disc. [Case values](example/case.json)

![Teaching case ta showing the shared initial measurements and the 165 degree supplemental projection](../../figures/g2_ta_case.png)

## Verification and calibration

The supplemental budget was one view for each of 324 replays and zero for the remaining 351. The audit reconciled 81,999 read offsets, including 81,675 initial rows, and checked both residuals for each of 1,890 candidate decisions. A wall-clock anomaly in one replay was resolved using the ledger order and kernel offsets. The second scoring run reproduced all 13 output files.

The five-disc calibration used in the subsequent holdout run set the measured score threshold to 0.05019914 with half-width 0.04032167. The corresponding zero-view values were −0.01104645 and 0.00540778. The model is limited to the discrete locations and bounded annular coefficient. Its conservative separation lower bound is zero. [Replay audit](replay-audit.json) · [Frame of reference and verification](../../docs/validation.md) · [Frozen method](../../config/frozen-method.json) · [Historical run manifest](SHA256SUMS)
