# Identifiability of the interior mass of a bouncing thin shell from its emitted light

Ronald Bibb · 18 December 2026 · Numerical data and code for the second edition, reserved DOI **10.5281/zenodo.25247268**. The [published first edition](https://doi.org/10.5281/zenodo.25082239) has its own archive.

Read the [numerical supplement](supplement/radial-shell-supplement.pdf) for the setup, constructions and bounds. Section 2.4 explains why all intermediate masses fit the three displaced observations on the same rebound. The article reports a synthetic measurement and makes no identification of an astronomical emitter.

[Download the complete numerical archive](supplement/reproduction.zip) or browse the [expanded files](reproduction/). Start with the [replay guide](reproduction/README.md). The [claim map](reproduction/CLAIM-MAP.md) connects the synthetic observations and the numerical certificates to each result, including the three sampling designs in Figure 1. The archive has SHA-256 `fec2f6185afc1ef9ded2ad7fc9d3ea6113669cdd44015ce7f6b13db1436b17e0`. Check individual files against the [file manifest](reproduction/SHA256SUMS).

## Supplement and figures

The [editable supplement](supplement/radial-shell-supplement.tex), [graphics, plotting programs and input log](supplement/figures/) and [checksums](supplement/SHA256SUMS) belong to this edition. With TeX Live or MacTeX installed, build from the repository root as follows.

    cd supplement
    latexmk -pdf -halt-on-error radial-shell-supplement.tex

Keep the article PDF alongside the supplement as `radial-shell-law.pdf` to follow the relative link back to the article. All numerical evidence is available here independently of the preprint. The public data link in the PDFs pins the [identical numerical files](https://github.com/RonBibb/radial-shell-law-pipeline/tree/3127ffe30e48e155cd0fb693b96c6ab7d4234725).

### Regenerating figures

Install NumPy, SciPy, Matplotlib and python-flint in a Python environment. Use the extracted numerical archive directory as the argument. The first three scripts generate article Figures 1–3 respectively. The fourth and fifth draw supplement Figures 1 and 2 respectively. The last draws supplement Figures 4 and 3. The file `figures/exact_receiver.log` supplies its exact-source receiver time series.

    python figures/make_sampling.py ../reproduction
    python figures/make_clocks.py ../reproduction
    python figures/make_shifted_mark.py ../reproduction
    python figures/make_constraints.py ../reproduction
    python figures/make_slowdown.py ../reproduction
    python figures/make_figures.py ../reproduction

Article Figure 1 shows the exact mass sets for three distinct choices of radii. Its point and interval labels use rounded values from §7.1. See `data/five-truth.json` for the reference mass and `expected/check_shifted_lower_endpoint.log` for the lower bracket. The two unique-mass cases use Theorem 6 and Corollary 7. Supplement §2.4 proves that the interval is filled, using the accompanying interval bounds.

In the reproduction directory, follow its README and use ordinary Python with assertions enabled throughout. Leave `PYTHONOPTIMIZE` unset and omit `-O` and `-OO`. Run `python verify_displaced_mass.py` for the endpoint and fourth-pair checks. Use `python verify_displaced_mass.py --full` to check the interior mass range and smooth-law box as well. The figure scripts alone do not certify the ranges.
