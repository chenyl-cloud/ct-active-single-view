# Held-out competition evaluation

The 21 competition discs were evaluated with the configuration calibrated on five teaching discs. Each disc had three initial 60° arcs starting at 0°, 90°, and 180°. The experiment compared nine localization conditions and five policies. The one-view policies chose from 14 eligible measurements on a 15° grid.

Of 2,835 replays, 1,908 read one committed supplemental row and 927 read zero. The full-angle references contained 181 enclosed holes. All reference holes contributed to the whole-disc evaluation for each replay, including holes missed at the proposal stage. [Per-replay data](evaluation/whole-disc.tsv) · [Replay audit](replay-audit.json)

## Nominal localization

Of the 63 disc–start conditions, 10 had no candidates. The remaining top-ranked reference labels were 41 hole, seven material, and five indeterminate. The primary endpoint used the 25 cases for which all five policies made a decision among the 48 initially ambiguous cases with a definite reference. This subset included 20 positive and five negative examples. The error rates average within each disc before class-wise averaging over discs.

| Policy | Native decisions | Common false-negative rate | Common false-positive rate | Common BER | BER counting abstentions as errors | Whole-disc recall | False positives per disc |
|---|---:|---:|---:|---:|---:|---:|---:|
| Largest angular gap | 40 | 50.00% | 0.00% | 25.00% | 34.72% | 6.63% | 0.06 |
| Tangent | 45 | 36.67% | 0.00% | 18.33% | 28.70% | 10.83% | 0.05 |
| Single location | 37 | 30.00% | 0.00% | 15.00% | 22.69% | 14.60% | 0.10 |
| Multiple locations | 38 | 16.67% | 0.00% | 8.33% | 42.36% | 18.52% | 0.06 |
| No additional view | 46 | 30.00% | 16.67% | 23.33% | 28.47% | 10.36% | 0.16 |

Whole-disc endpoints first average the three starts within each disc. A recall denominator includes every reference hole on the disc. The false-positive mean includes all discs. [Metrics and denominator counts](evaluation/metrics.tsv)

## Paired policy contrasts

The table compares each policy with the largest angular gap at nominal localization. The intervals are the 2.5th and 97.5th percentiles from 2,000 paired disc-level bootstrap draws.

| Policy | Recall difference (percentage points) | False-positive difference (per disc) |
|---|---:|---:|
| Tangent | +4.21 [1.43, 7.35] | −0.02 [−0.05, 0.00] |
| Single location | +7.98 [3.54, 13.47] | +0.03 [−0.03, 0.11] |
| Multiple locations | +11.89 [3.80, 21.59] | +0.00 [−0.05, 0.05] |
| No additional view | +3.73 [1.06, 6.19] | +0.10 [−0.03, 0.24] |

[All contrasts, intervals, and valid draw counts](evaluation/paired-bootstrap.tsv)

## Localization offsets

Offsets of ±D/4 and ±D/2 were applied along the major and transverse axes. Each affected replay was paired with the same disc, start, and policy at nominal localization. The two change columns count only paired cases with different supplemental views. Fallback counts are reported over all 477 supplemental replays per measured policy.

| Policy | Changed view / comparable pairs | Fewer / more missed holes | Fewer / more false positives | Fallbacks / supplemental replays |
|---|---:|---:|---:|---:|
| Largest angular gap | 0/424 | 0 / 0 | 0 / 0 | 0/477 |
| Tangent | 184/424 | 55 / 36 | 7 / 9 | 6/477 |
| Single location | 328/424 | 102 / 101 | 18 / 11 | 47/477 |
| Multiple locations | 310/424 | 76 / 99 | 11 / 15 | 9/477 |

Comparisons reuse the same discs. The bootstrap uses discs as its sampling unit. The projection-overlap stratum uses approximate projected footprints in the initial views. [Per-pair results](evaluation/offset-pairs.tsv) · [Offset intervals](evaluation/offset-effects.tsv) · [Stratified results](evaluation/strata.tsv)

## Prespecified case and interpretation

The 0° start on competition disc `01a` was the first eligible case in the display order. The multiple-location policy selected 135°. Its fixed core remained indeterminate after the measured projection, and the full-angle reference labeled the core as a hole. [Case values](example/case.json)

![Competition case 01a showing the initial reconstruction and 135 degree supplemental projection](../../figures/g3_01a_case.png)

Calibration included seven material-negative records for the measured policies and two for the zero-view control. Only five nominal material-negative cases, from three discs, entered the common-coverage comparison. The whole-disc recall gain and the abstention-as-error BER therefore describe distinct endpoints. The evaluation covers the sampled acrylic discs, geometry, angular grid, and discrete offsets. The constrained model provides a zero conservative lower bound on separation. The proposal area cap was 550 mm², and 10 initial conditions consequently had no candidates in the held-out study. [Coverage by condition](evaluation/proposal-coverage.tsv) · [Frozen thresholds](evaluation/thresholds.json)

The prediction seal preceded opening the 21 full-angle reference members. The verification reconciled the replay budget and checked the one-to-one matching cardinalities and denominators for all 2,835 replays. [Prediction seal](prediction-seal.json) · [Score seal](score-seal.json) · [Verification record](../../docs/validation.md) · [Historical run manifest](SHA256SUMS)
