# Reproducing the radial shell inverses

This package contains synthetic receiver data, forward generators, inverses, and independent checks for an ordinary spherical shell separating two Schwarzschild regions. It includes the data needed to compare the numerical values reported in the article. All quantities use G=c=1. The reference launch radius is one. Surface densities and pressures in the accompanying machine files are multiplied by 4π.

## What to run

Use a new output path for each invocation. The runner stops on a failed assertion, retains that run's output, and executes the selected profile serially with numerical library threads set to one.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py causal /tmp/radial-causal-results
```

The full replay uses `python reproduce.py all /tmp/radial-all-results`. The reference environment was Python 3.14.4 on Linux with python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0. Other environments may give different last digits and transcript hashes. Each acceptance assertion operates on numerical bounds or explicit outcome tests. The runner does not contact an external data service. The output directory for each stage contains its transcript and any generated observations, inferences or truth files. The top-level `run.json` records successful stages and package versions.

| Profile | Scientific question |
|---|---|
| causal | Can paired material emissions and causal stress bounds select both masses and a limiting material law? Includes two-phase equilibrium realization, tagged and unmarked records, incompatible timestamps, smoother alternatives and reversible-emitter ambiguities. |
| reflection | What information survives an unknown or radius-dependent rest frequency? Includes prepared-state calibration, finite receivers, two resolved directions, hysteresis and a separately labeled pointwise derivative test. |
| clocks | What integrated softness remains possible after a finite wait at a tuned radial threshold? Includes source uncertainty and an independent quadrature check. |
| line | What can be inferred under a calibrated line, and how does an unknown mass or frequency scale affect pressure? |
| tags | Which stiffness trends and pressures remain compatible with finitely many density data? |
| all | Runs these profiles in a fresh directory. |

## Main experiments

The five-pair and six-pair optical JSON files contain the two observation tuples [integer arrival time, integer relative frequency] at each registered pair. Divide by the declared unit. The radius values, masses, stress law, initial static calibration, and true emitter frequency are withheld from these inversions. The corresponding known-radius experiment has an additional R field and allows the emitter frequency to vary with radius. The continuous capture contains equal receiver-time cells (apart from the last cell), each recorded as [end time, four cubic interpolation samples including endpoints, uniform error]. The declared scale applies to each entry. Its two endpoints mark a return to the same unspecified radius. The phase-grid inverse receives no interior markers.

The `data/` directory provides the archived records and compact inference results used in the paper. The numerical runner regenerates its inputs from the forward models. The separate `expected/` directory contains the tested run manifest and selected transcripts. Some generator, inverse and scoring modules import the same physical formula library. Inverse programs consume only their declared measurement files and use only model parameters specified for their observation contract. The five-pair initial-value replay independently evolves the conservation equations and optical clock from launch; the forward generator integrates along radius. The variable-emitter score independently evolves along proper time. All known-mass, known-radius and unknown-source cases are explicitly distinguished.

The limiting five-tag model has continuous pressure and a one-sided change in its derivative. Six noncoincident tags allow an unobserved switch. Actual finite-precision bounds admit smooth alternatives and do not establish a literal phase transition. All observations in this package are mathematical or synthetic. The separate dwell benchmark uses the exactly tuned luminal source, not the impact used in either reflection fixture.

An additional standalone demonstration, `python src/smooth_contacts.py`, constructs an analytic effective law whose sound-speed squared attains zero and one only at two isolated states. It integrates the same launch preparation at two tolerances and checks opposing wrong-mass violations on a true bounce. This check relates to complete continuous paired data, not the finite chord theorem. The primary result is analytic. The illustrative integration uses floating-point SciPy. It has a separate execution receipt alongside the full-profile manifest.
