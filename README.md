# Exact intersections of Lagrange levels outside rational projective maps

Robin Gounder (Vaionex Corporation) and Samuel Schmidt (Vaionex Corporation and Cornell University). Correspondence to robin@vaionex.com.

[Paper](Exact-Intersections.pdf) · [LaTeX source](Exact-Intersections.tex) · [Release and checksums](https://github.com/Kohze/exact-lagrange-intersections/releases/tag/v1.1.0)

The manuscript proposes an exact dimension formula for high Lagrange levels along real analytic maps outside rational projective transformations. A further theorem keeps the original pair fixed and allows finitely or countably many extra real analytic maps translated independently and uniformly modulo one. With the original pair and the maps fixed, Theorem 28 allows all extra high levels to be chosen after the shifts are seen. The total dimension loss must stay below 0.30. The argument also covers compatible profiles in finite quotients. Corollary 29 allows a subsequence of the shifts to be chosen afterwards. For more than two arbitrary fixed, pairwise unrelated maps the extension is still conditional on the stated dynamical hypothesis. Later slope estimates use the companion paper on simultaneous Lagrange dimensions.

See the [companion preprint](https://github.com/Kohze/lagrange-dimension-transition/releases/tag/v1.0.0).

## Review status

This research preprint includes an AI disclosure. The proofs and novelty claims await independent review. The supplied checks cover selected supporting calculations and local statements. They do not establish the main theorems.

## Suggested review order

1. Check the original two-map argument, especially the periodic orbit return bound in Lemma 4 and its use after cylinder removal.
2. In [Section 16](Translated-Maps.tex), start with Theorem 22 for fixed data. Lemma 23 estimates the Fourier transform after conditioning on a cylinder. Lemma 24 controls the outgoing dyadic masses in mean square.
3. Theorem 25 treats the extra state information and the dependence on integer parts. Theorem 27 controls the last choice. Theorem 28 then varies all added observations by using compact families of incoming measures. Check equation (72) and the uniform approximation by restricted Lebesgue measures in particular.
4. The finite computations in [translated_maps.py](checks/translated_maps.py) check derivative identities, amplitude weights, finite quotient updates and a discrete circle model. The measure and exceptional set arguments require mathematical review.

## Reproduction

Keep Translated-Maps.tex next to Exact-Intersections.tex. Build the main TeX file with XeLaTeX three times for settled references. The build uses Times New Roman and newtxmath. Run the following from the repository root with Python 3.11, SymPy, NumPy, mpmath and SciPy installed.

```shell
python checks/run_checks.py
```

The JSON files contain the expected numerical outputs. The test runner works in temporary directories. The supplementary scripts, when present, check or regenerate their adjacent JSON reports.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). See [LICENSE.md](LICENSE.md).
