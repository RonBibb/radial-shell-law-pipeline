# Reproducing the radial shell inverses

This package contains synthetic receiver data, forward generators, inverses, and independent checks for an ordinary spherical shell separating two Schwarzschild regions. It includes the data needed to compare the numerical values reported in the article. All quantities use G=c=1. The reference launch radius is one. Surface densities and pressures in the accompanying machine files are multiplied by 4π.

**Edition of 18 December 2026.** Cite R. Bibb, *Reproducing the radial shell inverses*, numerical data and code accompanying *Identifiability of the interior mass of a bouncing thin shell from its emitted light* and its numerical supplement (same edition). The [claim-to-evidence map](CLAIM-MAP.md) connects each scientific claim to its inputs, command profile, named steps, pass criteria and numerical transcript.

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
| causal | Can paired material emissions and causal stress bounds select both masses and a limiting material law? Includes two-phase equilibrium realization, identified pairs and unmarked records, incompatible timestamps, smoother alternatives and reversible-emitter ambiguities. |
| reflection | What information survives an unknown or radius-dependent rest frequency? Includes prepared-state calibration, finite receivers, two resolved directions, hysteresis and a separately labeled pointwise derivative test. |
| clocks | What integrated softness remains possible after a finite wait at a tuned radial threshold? Includes source uncertainty and an independent quadrature check. |
| line | What can be inferred under a calibrated line, and how does an unknown mass or frequency scale affect pressure? |
| tags | Which stiffness trends and pressures remain compatible with finitely many density data? |
| all | Runs these profiles in a fresh directory. |

## Main experiments

The five-pair and six-pair optical JSON files contain the two observation tuples [integer arrival time, integer relative frequency] at each registered pair. Divide by the declared unit. The radius values, masses, stress law, initial static calibration, and true emitter frequency are withheld from these inversions. The corresponding known-radius experiment has an additional R field and allows the emitter frequency to vary with radius. The continuous capture contains equal receiver-time cells (apart from the last cell), each recorded as [end time, four cubic interpolation samples including endpoints, uniform error]. The declared scale applies to each entry. Its two endpoints mark a return to the same unspecified radius. The phase-grid inverse receives no interior markers.

The `data/` directory provides the archived records and compact inference results used in the paper. The numerical runner regenerates its inputs from the forward models. The `expected/` directory contains the 94 original transcripts, their run manifest and the saved standalone results. Some generator, inverse and scoring modules import the same physical formula library. Inverse programs consume only their declared measurement files and use only model parameters specified for their stated measurements and prior information. The five-pair initial-value replay independently evolves the conservation equations and optical clock from launch; the forward generator integrates along radius. The variable-emitter score independently evolves along proper time. All known-mass, known-radius and unknown-source cases are explicitly distinguished.

The limiting five-pair model has continuous pressure and a one-sided change in its derivative. Six separated pairs allow an unobserved switch. Actual finite-precision bounds admit smooth alternatives and do not establish a literal phase transition. All observations in this package are mathematical or synthetic. The prepared first-passage clock uses an exactly tuned luminal source. Its bound on integrated softness is plotted in supplementary Figure 3. The separate fixed-endpoint slowdown profiles are shown in supplementary Figure 2.

An additional standalone demonstration, `python src/smooth_contacts.py`, constructs an analytic effective law whose sound-speed squared attains zero and one only at two isolated states. It integrates the same launch preparation at two tolerances and checks opposing wrong-mass violations on a true bounce. This check relates to complete continuous paired data, not the finite chord theorem. The primary result is analytic. The illustrative integration uses floating-point SciPy. It has a separate execution receipt alongside the full-profile manifest.

## Checking this edition

From the unpacked directory, verify the manifest with `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux. To check the full-motion mass interval directly, run `python src/complete_mass_bracket.py` in the indicated environment. Its [transcript](expected/complete_mass_bracket.log) gives the panel counts, bounds and acceptance criterion. The [attempt ledger](expected/historical-attempts.tsv) identifies the historical executions and resource hold discussed in the claim map.

The original five profiles run 94 steps in total. This edition also documents 25 standalone commands. Run those separately using the commands in this guide or in Section 8 of the numerical supplement. The claim map links both groups to their inputs, acceptance tests and saved outputs. The historical 11 December numerical archive has SHA-256 1e786ec24e1a53ba28127ced9337bb423799cf2354313e0827b9d85c8138ffa0.

The words *tags*, *fixture* and *observation contract* persist in historical command names, fields and receipts. The paired optical inverses interpret each tag as two equal-radius events. Supplement §2.12 relaxes that identification by allowing a bounded difference in tortoise radius. In separate material-sampling controls it can denote a density or radius marker. A fixture is a synthetic preparation. An observation contract lists the measurements, error bounds and prior source information supplied to an inverse.

## Which trial masses admit a material interpolation?

Run `python src/finite_node_certificate.py` from the archive directory. It checks a four-pair example on the near-saturated rebound. At trial mass 0.20 all eight three-node chord tests pass. The shared-slope lower bound on the middle density increment exceeds the prescribed increment by more than 0.0000511 in densities scaled by 4π. The saved output is in [expected/finite_node_certificate.log](expected/finite_node_certificate.log). The published 11 December paper and 94-step archive are at [Zenodo](https://doi.org/10.5281/zenodo.25082239). An [earlier public pipeline snapshot](https://github.com/RonBibb/radial-shell-law-pipeline/tree/ea18404040e2e9472a751f01943f0e3125c075e8/reproduction) includes the complete-motion mass certificate. The present archive also includes the four-pair check.

For the finite-error test run

    python src/four_pair_forward.py NEW-DIRECTORY
    python src/four_pair_inverse.py data/four-pair-optical.json

Use a fresh directory for the generator. Compare its receiver and truth files with the corresponding files in `data/`. The inverse reads only the receiver file. The [expected transcript](expected/four_pair_inverse.log) records the recovered exterior, four radii and boosts, strict passage of every three-point test and exclusion of the interval [0.1999, 0.2001] by the shared material slope, even at total error 0.000001. Run `python src/tension_witness.py` for the separate negative-pressure example in the supplement.

## Which clock readings are attainable?

Both masses and both endpoint densities and pressures are fixed in these conditional examples. Run `python src/flight_envelope_certificate.py` for a regular cell from R=0.98 to 0.72 and `python src/simple_turn_clock.py` for the cell ending at the actual simple turn. The [regular-cell transcript](expected/flight_envelope_certificate.log) gives earliest, reference and latest times and a width of 11.50% of the reference coordinate time. The [turn transcript](expected/simple_turn_clock.log) gives the positive turn derivative and three absolute half-durations. The scripts use the same physical generator and directed quadrature routines as the other calculations. Their sampled endpoint states are supplied for these examples.

## Which interior masses fit three timed pairs?

Run `python src/three_pair_bounds.py data/three-pair-optical.json`. The [receiver file](data/three-pair-optical.json) contains the first, third and fifth pairs of the original five-pair saturated observation. The [inverse](src/three_pair_bounds.py) checks the time separation for each trial chord, which excludes the entire more extreme mass tail by the article's curvature argument. The [saved transcript](expected/three_pair_bounds.log) lists certified upper and lower cuts and their full widths for three input errors. The widths are necessary outer bounds.

## What happens if a mark misses the join?

Run `python src/imperfect_three.py NEW-DIRECTORY` in a new directory path. This generates seven three-pair records, then runs the same data-only mass-tail tests at the added 10^-8 error. The two exterior marks are fixed at 0.85 and 0.98 in launch-radius units. The generator changes the two material slopes and the middle mark. The [archived inputs](data/imperfect/) and [original transcript](expected/imperfect_three.log) include the adverse case whose two mass cuts are separated by about 97 percent of the generating interior mass. Output-file prefixes reflect the chosen output directory. These are necessary outer bounds, independent of the separate exact-waveform ambiguity argument.

## An unmarked switch, isolated off-axis pulses and unbounded flights

* Run `python src/four_pair_switch.py NEW-DIRECTORY` with a fresh output path. It builds and analyzes the four-pair cases with two measurements to either side of the material switch. The [receiver inputs](data/four-switch/) each contain reading pairs, scales and tolerances. The [mass-cut transcript](expected/four_pair_switch.log) covers the saturated and near-saturated sources at two errors. All admissible material laws are allowed in the inverse.
* Run `python src/switch_placement.py data/four-switch/exact.json`. With one abrupt switch between the two limiting slopes, each observed triple straddles the switch, and the reversed flank orientation would require a zero tangency residual. The [enclosures](expected/switch_placement.log) rule out this ordering throughout the full causal mass box.
* Run `python src/conditional_switch_radius.py data/four-switch/exact.json`. Using the bracket and order established for a single sharp switch by the preceding check, both [radius enclosures](expected/conditional_switch_radius.log) must cover the true transition. Smooth nearby laws are outside this conditional inference. The mass bounds used as input are valid for the full causal class.
* Run `python src/finite_aperture.py data/four-pair-optical.json`. The [aperture transcript](expected/finite_aperture.log) bounds frequency and flight-time changes for both true and alternative pulses in the specified geometric class. The [separate truth record](data/four-pair-truth.json) is used only to verify membership of the synthetic source in the class. The mass cut uses the optical readings.
* Run `python src/unbounded_clock_case.py`. The [regular-cell receipt](expected/unbounded_clock_case.log) establishes a strictly admissible, traversing profile and an upper extremal density above the ceiling with the same endpoint states. Arbitrarily long finite segment times follow from the clock theorem in the article.

## How closely must the material between three timed pairs follow its limiting chord?

Run `python src/clock_material_stability.py data/three-pair-optical.json`. The [saved transcript](expected/clock_material_stability.log) separates two uniform distances to the competitor's own mass-dependent chord from the absolute pressure enclosures at the specified radii. Inputs are three paired optical measurements and bounded reading errors. Clock residuals limit the integral of a concave density difference, and the shell's causal slope conditions control its pressure. The program covers the full finite mass enclosure, subdividing it into eight intervals for the clock estimates and another 16 per interval for chord pressures. It encloses each chord pressure by a midpoint and derivatives in the common observational parameters. At total per-reading error 1.0002e-8, the full ranges in 4πbp at R/b = 0.86 and 0.93 have widths below 3.83e-5 and 2.78e-5, respectively.

## Which mass differences do the three noisy pairs actually admit?

Run `python src/finite_noise_mass_witness.py data/three-pair-optical.json data/finite-noise-witnesses.json`. The first input is the same twelve receiver readings used for the outer mass cuts. The second [input](data/finite-noise-witnesses.json) lists explicit physical parameter paths used only in this constructive forward check. The candidate search was seeded with the synthetic generator. The acceptance check evolves the specified shells and compares directly with the receiver file. Candidate shells may differ in exterior mass, carrier, radii, and turn time on the common receiver clock. The samples do not impose a known switch location or count on each candidate. Every point along the paths must give all twelve predictions in the same reported boxes, with the original time and frequency units. The [receipt](expected/finite_noise_mass_witness.log) gives both endpoints, width and maximum verified residual at three bounded uncertainties. The simple-turn quadrature and the interpolation remainder certify a continuum of interior masses. The measured record is fixed. Exact light curves of the candidates can differ.

Run `python src/correlated_clock_cuts.py data/three-pair-optical.json` for the matching necessary upper bounds. This [test](src/correlated_clock_cuts.py) propagates derivatives with respect to the twelve shared raw coordinates and verifies six strict mass-tail exclusions. Its [receipt](expected/correlated_clock_cuts.log) gives the cut intervals and residual signs. The default check uses three supplied pairs alone; the optional `--search` reruns the 37-step bisection used to choose the mass cuts. At the largest tested error the witness lower width is 8.5e-6 and the full outer width is 2.306e-5 in units of the reference launch radius. This earlier proof bracketed the mass diameter within a factor of 2.72. The final certificate below identifies the entire compatible interval. The continuum witness and the upper bounds need no common launch preparation for competing shells.


## Sharp mass intervals and the error of one estimate

Run `python src/sharp_mass_interval.py data/three-pair-optical.json data/sharp_centers.json data/sharp_paths.json` from the archive root, with assertions enabled. The [combined verifier](src/sharp_mass_interval.py) uses the same twelve paired reading coordinates as the earlier three-pair experiment. The numerical centers and parameter knots in the two additional inputs are proposals. The program certifies six physical roots, verifies the minimizing signed-clock corner for each root over the full raw error box and its mass enclosure, and checks 52 segments joining the two extremes through physical shells. It checks ordinary traversal, causal slopes, a simple turn and every computed reading along the paths. The [complete transcript](expected/sharp_mass_interval.log) gives directed endpoint, diameter, half-diameter and midpoint bounds for the three error levels. Supplement §2.2 gives the strict outer-tail and connectivity proofs.

Within this measurement model every interior mass between the two endpoints occurs. At total error 1.0002e-8 the compatible mass diameter lies inside [0.0000149385955, 0.0000149385967] in the common launch-radius unit. For any single estimate the worst case is at one of the two endpoints. Their midpoint attains the smallest worst-case absolute error for these reported data, between 0.00000746929775 and 0.00000746929835 in that unit. Exact readings, exterior mass, carrier, tagged radii and material may differ between admissible shells. No stochastic measurement distribution is assumed.

## How a shell slows between two measured radii

Run `python src/dwell_order_certificate.py`. Its first check uses the inner two pairs in [the receiver file](data/three-pair-optical.json). The dimensionless ratio of the change in mean arrival times to the change in half-durations gives a speed smaller than both endpoint Doppler contrasts. The result survives a total absolute error of 1.0002e-8 per coordinate. With these same numbers treated as separate bounded-angle event centroids, a second check still proves an interior speed deficit greater than 0.0001022 under the radius, impact parameter and precision assumptions in supplement §2.7. The remaining computations use a separate regular cell with fixed masses and endpoint densities and pressures. They check the causal derivatives and compare an isolated near-rest point with a band of near-rest material at identical minimum density shortfalls. The [transcript](expected/dwell_order_certificate.log) reports the limiting coefficients and finite halving checks. The predictions concern shell coordinate time across this cell, which differences of paired half-durations would measure. The cell example supplies no turn or independent measurement of the density shortfall.

## Opposite-leg radius registration

Run `python src/registration_error.py data/three-pair-optical.json data/registration-centers.json` from the archive root with assertions enabled. The [verifier](src/registration_error.py) compares the six reference emissions with the [rounded readings](data/three-pair-optical.json) and uses the [two proposed parameter centers](data/registration-centers.json) to certify two common rebounds with the same twelve **ideal** readings and the same exterior mass. Their interior masses differ by 0.0002 launch radii while both have opposite-leg tortoise-radius discrepancies below 0.000002347 launch radii. The finite certificates give a lower bound on the possible mass span. The local derivative test gives a width of at least 84 times the allowed discrepancy for sufficiently small discrepancies, with unspecified onset. A separate inequality excludes monotone speed on the two traversed intervals at a discrepancy of 0.00006 launch radii for the first four pulses under the direct-ray, radius and reading-error assumptions of supplement §2.12. The [expected transcript](expected/registration_error.log) reports the mass offsets, signed slips, rank and speed tests.

## Testing a radius assignment with resolved spherical flashes

Generate six time-separated instantaneous flashes with `python src/flash_forward.py NEW-DIRECTORY`. Use a fresh directory. The [forward model](src/flash_forward.py) uses the actual radial arrival epochs of the benchmark shell and integrates its direct Schwarzschild ray delays. Compare the generated [receiver packets](data/flash-packets.json) and [separate generating states](data/flash-withheld.json) with the archive copies. The [generation receipt](expected/flash_forward.log) also shows how continuing emission introduces a different spectral boundary.

Run `python src/flash_packet.py data/flash-packets.json`. The [finite-data inverse](src/flash_packet.py) receives the four measured arrival times and reciprocal frequencies for each isolated flash, their units and the reciprocal-frequency step. It uses the declared radius, compactness and speed-to-carrier ranges in supplement §2.13. The [optical transfer module](src/flash_transfer.py) supplies directed quadrature for generation and rational-coefficient series for inversion. For any exterior with 0 < 2M/R < 1 and normalized frequency step 0 < q ≤ 0.05, the exact onset and three equally spaced reciprocal-frequency levels identify the single-flash radius and exterior mass. Three levels leave a local continuum at interior physical states. The full-domain proof encloses the scaled derivatives, Jacobian determinant and radial scale change on the closed compactness and step rectangle. The numerical receiver-error bounds retain the priors stated above. At nonzero errors it directly encloses the local curvature from the corrected spectral coefficients. At all three tested precisions only three opposite-leg links survive; if each sampled radius emitted once on each leg this identifies the assignment. Separate geometry bounds allow two assignments at the least precise setting. The [inverse receipt](expected/flash_packet.log) reports the full domain check, single-flash enclosures and both link tests. The [forward receipt](expected/flash_forward.log) additionally compares the two exact radial mass rivals with the new angular crossings using onset times to identify the packets. Each rival is excluded at the first three error budgets. At the fourth, no individual crossing excludes either. The experiment uses four readings per flash, while the earlier radial three-pair mass record provides one reading per event.

## Measuring an interior slowdown with separate emission radii

Run `python src/unregistered_tracks.py data/flash-packets.json data/flash-small-rivals.json`. From the [six receiver packets](data/flash-packets.json), the [verifier](src/unregistered_tracks.py) uses one shared unknown exterior mass and carrier to bound the motion on contraction and expansion separately. At the finest error budget an intermediate speed is more than 0.000695 of the speed of light below both measured endpoints on each leg, without a cross-leg radius equality. The verifier then uses the six [candidate radial states](data/flash-small-rivals.json) as starting proposals for directed root and angular-delay tests. Each of the three budgets admits two actual shells agreeing on all twelve ideal radial readings and fitting every coordinate of the six finite packets. Their interior-mass separations give lower bounds, respectively 2.5×10⁻⁸, 2.5×10⁻⁶ and 2.5×10⁻⁵ launch radii. See the [numerical receipt](expected/unregistered_tracks.log) and supplement §2.14.

The [same-leg mass bound](src/unregistered_mass_bound.py) runs with `python src/unregistered_mass_bound.py data/flash-packets.json`. At the finest declared errors it uses the common exterior and carrier allowed by all six flashes. The three outward marks supply two successive flight-time differences. The all-law density chord bounds exclude both complete interior-mass tails without imposing equality between any inward and outward emission radius. The [outward flight receipt](expected/unregistered_mass_bound.log) encloses every compatible interior mass between 0.174 and 0.178 launch radii. The exact bounds and the full feasible set within this envelope remain undetermined.

### Complete-record mass ambiguity and finite timing stability

The article proves the two-contact criterion and the relative open-density corollary from the continuous junction and material equations. The previously supplied complete-motion mass certificate gives the finite-interval example. From this directory the two additional commands are

    python src/check_surface_energy.py
    python src/local_clock_condition.py data/three-pair-optical.json

The first checks the surface dominant-energy condition at launch over the previously certified full mass range. The second computes the local response of each of the two matched clock cuts to the twelve rounded readings. It uses high-precision point arithmetic, while the separate sharp-mass certificate supplies the rigorous attainable intervals.

### An exact ambiguity when one observation moves

For the same saturated source, the exact triple (0.85, 0.88, 0.98) in launch-radius units meets Theorem 6. Moving only the middle emission to 0.89 permits two actual masses 0.05 launch radii apart. All three pair memberships remain exact. The scripts construct the generating fixture, target equations and proposed root centers. Run the following commands from this directory.

    python src/missed_join_finite.py
    python src/missed_join_pressure.py
    python src/missed_join_forward.py

The first command checks the four-variable interval inclusion, brackets the remaining flight to a simple turn, and verifies the admissible continuation. It imports the constitutive and optical functions in [missed_join_witness.py](src/missed_join_witness.py). The pressure check verifies the two launch energy conditions from the enclosed outer enthalpies. The independent high-precision forward reconstruction uses mpmath and compares the twelve observables directly. The exact conclusion comes from the interval tests. [Existence receipt](expected/missed_join_finite.log) · [Launch conditions](expected/missed_join_pressure.log) · [Independent forward calculation](expected/missed_join_forward.log)

An earlier qualitative robustness check used strict root-box signs at 0.05 and 0.001 mass offsets. The small-offset verifier supplies the second box. The basic fourth-mark check gives the fourth pair of the generating and 0.05-offset shells. The sharp endpoint construction below instead computes the heaviest and lightest masses and compares their fourth pair.

    python src/missed_join_small.py
    python src/check_fourth_mark.py

[Small-offset root](expected/missed_join_small.log) · [Intermediate rival's fourth-mark predictions](expected/check_fourth_mark.log)

### Sharp mass result for the exact displaced design

Run the following commands from the root of this extracted archive after installing the pinned requirements. All programs use the delivered inputs, run locally and require no network services.

    python verify_displaced_mass.py
    python verify_displaced_mass.py --smooth
    python verify_displaced_mass.py --full

The first command checks the excluded lower tail, the attained lower endpoint and the separate fourth observation at the two endpoint masses in seconds. The second adds the finite box of calibrated targets with two smooth admissible fits, at fixed masses 0.04 and 0.12. The full option also checks every intervening mass in the original nominal three-pair record. It processes the closed mass slabs serially, reporting occasional progress; allow roughly one to two hours on a current single CPU core. The original 94-stage optical and material suite remains available separately with the established runner.

The [mixed-cell chord check](src/check_shifted_soft_cut.py) excludes masses below its matched clock root. The [sharp endpoint](src/check_shifted_lower_endpoint.py) verifies the two clock mixtures, the simple turn and the continuation to launch. The [fourth-pair test](src/check_endpoint_fourth.py) gives the new normalized coordinates for both endpoint shells and their box-touching radius. Article Corollary 7 supplies all-mass exact identification with this fourth pair. [Chord exclusion](expected/check_shifted_soft_cut.log) · [Attained lower endpoint](expected/check_shifted_lower_endpoint.log) · [Fourth pair](expected/check_endpoint_fourth.log)

The [full verifier](verify_displaced_mass.py) runs the near-generating mass continuation, the two intermark flight covers, the inner returns and the pressure checks on complete closed intervals. The tabulated slopes, switch proposals and polynomial coefficients are proposed bounding aids. The interval tests establish admissibility and matching over the whole covered domain. The [smooth-fit verifier](src/displaced_mass_range/robust_box_centered.py) treats the three boosts and three half-durations as independent calibrated targets at fixed radii, exterior, carrier and epoch, then checks the strict face signs used in the smooth-law existence proof in supplement §2.4. [Smooth-fit receipt](expected/robust_box.log)

The [terminal checks](expected/displaced-mass-range/CHECKS.txt) give the expected PASS lines in execution order. The same folder preserves the original detailed transcripts, including run-specific elapsed times. The full command hides those timings. Its progress percentages refer to the current set of closed slabs.
