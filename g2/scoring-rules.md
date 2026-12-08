# Teaching-set scoring rules

## Reference labels and matching

The scoring process opens the reference segmentations after selection, replay, and both residuals have been sealed. Upsample each candidate component and its fixed core to the official 512 × 512 grid by nearest-neighbor interpolation in the original orientation. Infer the binary air value from the image corners. Eight-connected air touching the image boundary is exterior air. Each remaining eight-connected air component is an enclosed reference hole.

A core that overlaps exterior air receives an indeterminate label. A core is labeled as a hole if one reference hole covers at least half of it. A core with zero hole overlap is labeled as material. Other overlaps are indeterminate.

For whole-disc scoring, match predicted positive components to enclosed holes using an intersection-over-union threshold of 0.20. Maximize the cardinality of the one-to-one matching, then its total intersection over union. Evaluate each replay separately. Every enclosed hole contributes to its recall denominator.

## Threshold calibration

Use nominal-location candidates with a definite reference class and two feasible explanations for the initial data. Exclude the held-out teaching disc from its own calibration fold. The four additional-view policies share one threshold. Repeated observations of the same disc, start, candidate, and measured angle count once. Calibrate the zero-view control separately.

Candidate thresholds include zero, the observed scores, midpoints of consecutive scores, and values immediately outside the observed range. Compute each class error separately with equal weight per disc. Minimize balanced error rate, breaking ties by distance to zero and then by the smaller signed threshold. If one class is absent, use the prespecified zero threshold. The abstention half-width is the 10th percentile of the absolute training margins, or zero for an empty fold. A score within the closed band produces an abstention. Above and below the band, predict hole and material, respectively. Preserve the initial decision when only one class was feasible. Preserve the flags for infeasible models and indeterminate references. Estimate an additional calibration using all five teaching discs for the holdout experiments.

## Reporting and model scope

Evaluate the primary endpoint on initially ambiguous top-ranked candidates with definite references and a decision from all five policies. Report native coverage and a sensitivity analysis that counts each abstention as an error. For each reference class, average error rates over discs with a denominator for that class. The balanced error rate is the mean of the two class rates and is undefined if either class is absent. Report whole-disc recall and false positives for each replay. Retain the start angle as a repeated condition within the disc.

Use 2,000 paired bootstrap draws with the disc as the resampling unit and a fixed seed. Mark draws with a missing denominator as undefined. Stratify candidates by proximity to the exterior, elongation, and initial-view projection overlap. Pair each offset with nominal localization within the same disc, start, and policy.

A centered circular hole in an ideal homogeneous background gives the same fan-beam chord profile at every angle. The constrained model covers a discrete set of locations and one bounded annular coefficient. Its numerical minimum is a feasible upper estimate of the modeled separation and its conservative lower bound is zero. The experiment supports interpretation within the sampled locations and geometry.
