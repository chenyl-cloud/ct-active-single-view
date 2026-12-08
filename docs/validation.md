# Artifact and numerical verification

The original experiment was checked using the recorded acquisition traces, raw measurement rows, full-angle reference segmentations, and separate numerical implementations. The checks below characterize artifact integrity and reproducibility.

| Study component | Verification |
|---|---|
| Teaching data and geometry | Compared 11 input members byte-for-byte with the official v1.4.0 teaching archive. Checked independent orientation and scale controls, the discrete adjoint, and the transaction preceding the single additional read. |
| Teaching experiment | Reconciled 675 replays with 81,999 kernel reads, including 324 committed additional views. Recomputed the matching and threshold statistics. Thirteen scoring outputs agreed byte-for-byte in a second run from the same inputs. |
| Held-out experiment | Reconciled 2,835 replays with the kernel trace and verified each of 1,908 added rows against the official archive. Recomputed 9,225 candidate decisions, all one-to-one matchings, 180 metric rows, 270 stratified rows, and the 2,000 paired disc-bootstrap draws. |

The held-out check included 7,623 initial capture reads and 344,943 measurement reads during replay. For four cases, the host wall clock moved backwards between controller preflight and initial reading. The SQLite event sequence and kernel trace both placed each supplemental read after the committed selection. [Teaching replay audit](../results/G2-001/replay-audit.json) · [Held-out replay audit](../results/G3-001/replay-audit.json) · [Held-out scoring seal](../results/G3-001/score-seal.json)

## Verification levels

- **Distribution integrity.** The root [SHA256SUMS](../SHA256SUMS) checks the files shipped with this version.
- **Software verification.** The data-free tests cover the discrete adjoint, one-to-one matching, the abstention band, the frozen parameter and source hashes, and the published holdout tables against their scoring seal. They run from a clean checkout, locally and in continuous integration. [Test command](reproduction.md#verify-a-checkout)
- **Historical study integrity.** The run-level manifests describe the complete experimental records. Their paths are relative to the original project root for G1 and to the run directory for G2 and G3. These manifests describe a larger archive than the distribution. The historical G3 score seal and source lock record the original implementation, while the configuration directory supplies the hashes for a fresh run of this distribution. The preprocessing, selection, decision thresholds, and reported values are shared by both records. [G1 manifest](../results/G1-001/SHA256SUMS) · [G2 manifest](../results/G2-001/SHA256SUMS) · [G3 manifest](../results/G3-001/SHA256SUMS) · [Distribution configuration](../config/frozen-method.json)
