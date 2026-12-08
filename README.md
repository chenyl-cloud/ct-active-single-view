# Single-view supplemental industrial CT

[中文概览](README.zh-CN.md) · [Experimental protocol](docs/protocol.md) · [Reproduction guide](docs/reproduction.md)

This repository studies how localization error affects the choice and diagnostic value of one additional fan-beam CT projection. Each replay starts from a 60° measured arc of an acrylic disc, fixes the highest-ranked candidate, and reveals at most one preselected view from the Helsinki Tomography Challenge 2022 (HTC2022) acquisition. Five teaching discs were used for calibration. The frozen design was then evaluated on 21 held-out competition discs.

## Held-out results

The 21 discs contained 181 enclosed reference holes. Across 63 disc–start combinations, 10 had no candidates and remained in the whole-disc denominator. Of 2,835 replays, 1,908 used one additional measured view and 927 used the initial views alone.

| Policy | Whole-disc recall | False positives per disc | Common-coverage BER | BER counting abstentions as errors |
|---|---:|---:|---:|---:|
| Largest angular gap | 6.63% | 0.06 | 25.00% | 34.72% |
| Tangent | 10.83% | 0.05 | 18.33% | 28.70% |
| Single location | 14.60% | 0.10 | 15.00% | 22.69% |
| Multiple locations | 18.52% | 0.06 | 8.33% | 42.36% |
| No additional view | 10.36% | 0.16 | 23.33% | 28.47% |

At nominal localization, the multiple-location policy increased mean whole-disc recall by 11.89 percentage points relative to the largest-gap policy. The paired 95% disc-bootstrap interval was [3.80, 21.59] percentage points. The false-positive difference was 0.00 per disc, with an interval of [−0.05, 0.05]. Localization offsets changed its selected view in 310 of 424 matched comparisons. Among those changes, 76 reduced the number of missed holes and 99 increased it.

Balanced error rate (BER) averages the two class error rates. The shared, decidable population comprised 25 of 48 eligible nominal cases and included only five material-negative cases from three discs. The two BER columns therefore reflect different coverage assumptions. The evidence covers the sampled discs, their scan geometry, and the specified discrete offsets. [Held-out report](results/G3-001/RESULTS.md) · [Point estimates](results/G3-001/evaluation/metrics.tsv) · [Paired intervals](results/G3-001/evaluation/paired-bootstrap.tsv)

## Case study

Competition disc `01a`, 0° start. The multiple-location policy selected 135°. The fixed core remained indeterminate, while the full-angle reference labeled it as a hole. The figure shows the initial reconstruction, both feasible explanations, predicted separation, and the measured projection.

![Case 01a showing the initial reconstruction, hole and material explanations, and the measured 135 degree projection](figures/g3_01a_case.png)

[Case data](results/G3-001/example/case.json) · [Teaching-disc case](figures/g2_ta_case.png) · [Figure provenance and license](docs/data.md#data-and-figure-attribution)

## Repository guide

| Component | Purpose | Evidence |
|---|---|---|
| [g1](g1) | Data integrity, fan-beam geometry, and single-view access | [Geometry and acquisition validation](results/G1-001/README.md) |
| [g2](g2) | Candidate generation, view selection, scoring, and calibration | [Teaching-set report](results/G2-001/RESULTS.md) · [Frozen configuration](config/frozen-method.json) |
| [g3](g3) | Held-out ingestion, replay, scoring, and audit | [Held-out report](results/G3-001/RESULTS.md) · [Verification](docs/validation.md) |

Start with the historical reports and the [result-table schema](docs/results-format.md) to inspect the estimates without data downloads. The reproduction guide provides a data-free software check and the full teaching and held-out workflows for Linux or WSL 2. [Reproduction guide](docs/reproduction.md) · [Release checksums](SHA256SUMS)


## Verification coverage

The data-free checks validate the distributed digests and the geometry, selection, and scoring routines exercised by the unit suite. Full numerical replay uses the checksummed HTC2022 teaching and competition archives on the documented Linux environment. [Reproduction](docs/reproduction.md)

## Citation and reuse

Cite HTC2022 alongside the software when using its measurements or their derivatives. [Dataset attribution](docs/data.md) · Cite the [exact release](https://github.com/chenyl-cloud/ct-active-single-view/releases/tag/v1.0.2) using the [citation metadata](CITATION.cff). See the [software and research artifact notices](NOTICE.md) for source attribution and applicable licenses.
