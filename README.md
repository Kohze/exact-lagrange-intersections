# Exact intersections of Lagrange levels outside rational projective maps

Robin Gounder (Vaionex Corporation) and Samuel Schmidt (Vaionex Corporation and Cornell University). Correspondence to robin@vaionex.com.

[Paper](Exact-Intersections.pdf) · [LaTeX source](Exact-Intersections.tex) · [Release and checksums](https://github.com/Kohze/exact-lagrange-intersections/releases/tag/v1.0.0)

The manuscript proposes an exact dimension formula for high Lagrange levels along real analytic maps outside rational projective transformations. The extension to more than two maps is conditional on the stated dynamical hypothesis. Later slope estimates use the companion paper on simultaneous Lagrange dimensions.

See the [companion preprint](https://github.com/Kohze/lagrange-dimension-transition/releases/tag/v1.0.0).

## Review status

This research preprint includes an AI disclosure. The proofs and novelty claims await independent review. The supplied checks cover selected supporting calculations and local statements. They do not establish the main theorems.

## Reproduction

Build the TeX file with XeLaTeX three times for settled references. The build uses Times New Roman and newtxmath. Run the following from the repository root with Python 3.11, SymPy, NumPy, mpmath and SciPy installed.

```shell
python checks/run_checks.py
```

The JSON files contain the expected numerical outputs. The test runner works in temporary directories. The supplementary scripts, when present, check or regenerate their adjacent JSON reports.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). See [LICENSE.md](LICENSE.md).
