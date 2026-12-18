# Directed checks for the three displaced pairs

All intervals use the exact reference at radii 0.85, 0.89 and 0.98 with launch radius one. The frequencies, times, marks and generating material are reconstructed from the shell equations in the supplied programs. Numerical parameters that guide a subdivision, polynomial approximation or witness search acquire evidentiary force only through the directed tests.

| Transcript | Closed mass band or observation set |
| --- | --- |
| range-outer.log and outer-maximum-check.log | Outer return equations on 1,000 offsets from 0 to 0.05 below the generating mass. The latter replay also records the maximum contraction and image ratio. |
| zero-offset-derivatives.log | The physical reductions begin at zero and become positive. All 1,000 slabs have admissible material derivatives. |
| range-inner.log | Absolute first-mark time, material conditions and a regular turn on 12,500 upper-band slabs. |
| sharp-clock-low.log and sharp-clock-high.log | Both intermark times on the low and intermediate mass bands. These overlap the upper band. |
| sharp-core-all.log | Absolute first-mark time through the unobserved inner turn, including the range of possible starting enthalpies, on both lower bands. |
| positive-pressure.log | Positive pressure and dominant energy over the fitted outer mixtures and their launch extensions. |
| robust-box-final.log | Opposite residual signs on the six faces of a calibrated target box, independently at masses 0.04 and 0.12. |

The [terminal checks](CHECKS.txt) reproduce the outcome lines without historical elapsed times. In the archive root, run `python verify_displaced_mass.py --full` to execute the full set. An earlier twelve-number experiment with the innermost radius 0.84 has separate inputs, assumptions and receipts.

The [optional diagnostic patch](maximum-report.patch) is the exact difference used for outer-maximum-check.log. It collects each already-accepted interval upper bound and prints their maxima. To reproduce that independent transcript, apply it in a separate archive extraction with `patch -p1 < expected/displaced-mass-range/maximum-report.patch`, then run `PYTHONPATH=src python src/displaced_mass_range/range_outer_replay.py 0 1000`. The standard full command needs only the original archive.
