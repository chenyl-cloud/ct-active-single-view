# Data isolation and fan-beam geometry

The first experimental stage verified the five teaching acquisitions, the separated scoring references, and the single-view access contract. The implementation used a matrix-free Joseph projector and its discrete transpose. [Study protocol](../../docs/protocol.md) · [Verification record](../../docs/validation.md)

## Inputs and read contract

The teaching cohort comprises four perforated acrylic discs (`ta`–`td`) and one solid disc, each approximately 70 mm in diameter. The five measured inputs total 7,548,947 bytes. Five segmentations were reserved for scoring, and one unsegmented `ta` full-angle filtered-backprojection image was used for orientation. The measured members initially came from a pinned teaching mirror and were checked against the official per-file MD5 values. Subsequent comparison with the official v1.4.0 teaching archive confirmed all 11 member files byte-for-byte. [Teaching input manifest](teaching-manifest.tsv) · [Dataset provenance](../../docs/data.md)

Selection takes place in a restricted process. The controller supplies the initial acquisition rows and may return one additional row after the broker commits the chosen index in SQLite. In the verification case, three starts of the restricted process accessed the same initial 121 rows, and one extra 180° row was returned. The corresponding 4,480-byte read began at byte 1,612,800 and matched row 360 of the source array. Attempts to open the controlled data directly were blocked during the audited replay. [Kernel-read audit](final/audit.json)

## Geometry and numerical checks

| Parameter | Verified value |
|---|---:|
| Measured rows × detector channels | 721 × 560 |
| Angle sampling | 0°–360° at 0.5° |
| Source-to-origin distance | 410.66 mm |
| Source-to-detector distance | 553.74 mm |
| Detector pitch after binning | 0.200 mm |
| Effective pitch in the image plane | 0.1483223173 mm |
| Detector center index, zero-based | 279.5 |
| Square field of view | 75.9410 mm |

The 0° source is at (0, −410.66) mm. The detector center is at (0, 143.08) mm and channel index increases along +x. Positive angles rotate the geometry counterclockwise, while array row index increases downward. The reversed 180° measurement for `ta` retained a 2.44% relative difference from its 0° counterpart. Both orientations are modeled explicitly.

The off-center circle control gave the expected detector-centroid signs for the four cardinal views. Its backprojection peak was within 0.1975 mm of the analytic center. Three fixed-seed adjoint tests gave a maximum relative inner-product difference of 6.69 × 10⁻¹⁶. For the solid disc, the held-out tangent RMSE was 0.244 detector channels (maximum 0.505). The `ta` orientation test gave a relative reprojection residual of 2.95% for the source orientation and 12.67% for the closest alternative. An independent limited-angle filtered backprojection gave correlations of 0.9842 and at most 0.3362, respectively. [Numerical geometry results](final/geometry.json) · [Projector implementation](../../g1/fan.py)

## Grid selection

The table summarizes three single-threaded measurements per grid using the same 121 × 560 solid-disc block. Times are medians for one operator call. Peak memory is the maximum observed across the three runs. Numerical and measured errors are relative L2 values.

| Grid | Pitch (mm) | Numerical error | Measured residual | Projection (s) | Adjoint (s) | Peak memory (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| 128 × 128 | 0.5933 | 0.4148% | 5.4687% | 0.084 | 0.093 | 71.0 |
| 256 × 256 | 0.2966 | 0.2067% | 5.4359% | 0.195 | 0.202 | 114.5 |
| 512 × 512 | 0.1483 | 0.0992% | 5.4331% | 0.579 | 0.621 | 224.3 |

The 256 × 256 grid was selected for the subsequent development experiments. Its numerical error was about half that of the 128 × 128 grid. At 512 × 512, the measured residual decreased by about 0.003 percentage points and the projection cost rose by about a factor of three. These observations concern the geometry control and the stated single-threaded run.

[Reproduction guide](../../docs/reproduction.md#teaching-data-and-geometry) · [Source manifest](final/source.sha256) · [Historical run manifest](SHA256SUMS)
