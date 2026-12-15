# Independent checks of the plasma boundary result

A useful review can be as small as one independently computed number. Pick the question that matches your expertise. [Record what you tested](https://github.com/patrickiben/stellarator-mhd-cap/issues/new?template=validation.yml), including negative findings. Please distinguish rerunning the supplied software from deriving an estimate or solving the equations independently.

## 1. Does another solver place the boundary in the same location?

**Start with cylinder A.** It avoids the inner conductor and curvature. Compare [the model](paper/main.tex) and [theorem inputs](paper/main.tex#L155-L188) before comparing outputs. Use the public [Fourier data](symmetry/profiles.json) only for the final comparison if you want a blind test.

- Set reference radius 1, wall radius 2, effective radius 2 and axial period 4π. With φ the axial phase, set the wall radius to 2 exp[0.0001 (cos(2θ + φ) + cos(−3θ + 2φ))].
- Match the paper’s **fixed circulations**, including the outer azimuthal coefficient 1/2, zero inner azimuthal coefficient and both axial coefficients 2. Use curl-free fields in both regions, axis regularity, tangency on each boundary and a current sheet at the interface. Solvers that hold fluxes instead of circulations need a separate equivalence check.
- Impose the same phase origins, stellarator symmetry and zero mean of **log-radius**. Fit the log of the radius in these coordinates. For a complex Fourier convention, combine each conjugate pair to recover the real cosine amplitude. Do not compare a lone half-amplitude to a full cosine.

The two real cosine amplitudes should fall in the following windows **for the solution in the theorem’s neighborhood**. Each window is the approximate coefficient ± the paper’s upper error bound.

| (m, n) | Trial amplitude | Absolute error allowance |
| --- | ---: | ---: |
| (2, 1) | 9.59493107337364972 × 10⁻⁵ | 5.125 × 10⁻¹² |
| (−3, 2) | 1.74439240256224686 × 10⁻⁵ | 9.326 × 10⁻¹² |

Report the resolutions, convergence trace, phase convention, constraint residuals and your numerical uncertainty. An overlap supports consistency. A miss calls for checking these quantities and the solution branch first. A floating-point solve alone cannot establish or refute the continuum proof.

For a first comparison, the exact input rows for [A](public_kit/scratch/witness_straight_1e4.txt), [B](public_kit/scratch/witness_straight_2e4.txt) and the [shell](public_kit/scratch/witness_curved_1e4.txt) are also available individually. The interactive explorer exports the cosine coefficients as CSV.

## 2. Can a high-frequency mode escape the tail estimate?

Independently derive the frequency split and the interaction bound starting at the [three-tier estimate](paper/main.tex#L780-L788). Test the boundary modes at 10, including both signs. Track the weight, the direction of rounding and the shift of the output frequency. Compare the [dyadic implementation](public_kit/exact_rational/dyadic_sf_field.py) with [the MPFR predicate](public_kit/mpfr/tiers12_iv.h#L24-L33).

**Reading note.** An introductory comment in the frozen C header says 3.2. The actual predicate and paper use ω ≤ 17/4, equivalent to wave number ≤ 13/4 = 3.25. Use the exact predicate. The archived files have been left unchanged.

## 3. Do the numerical hypotheses match the mathematical deduction?

Choose one case. Start from a [new run](REPRODUCE.md), list its 9 or 13 inequalities, and match the rational endpoints, scale and strictness with the [Lean theorem](public_kit/lean4/StellaratorProof/MainTheorems.lean). The larger computed radius at NK-4 and the prescribed radius at NK-6 serve different purposes. A build alone cannot detect a misidentified physical input.

## 4. Can you reproduce the asymmetry estimate without the proof code?

Use the [paper alone](paper/main.pdf) to bound the uniform error of the leading modes. Find pairs of points with equal values for a continuously symmetric approximation and widely separated trial values. Compare with the [two-point calculation](symmetry/two_points.py) and [optimal distance derivation](symmetry/Symmetry-distance.txt). Try changing the symmetry direction. A single direction does not suffice for a lower bound over all directions.

## Share a useful result

Give the commit or DOI, case, first checked inequality or quantity, mathematical conventions, and your output with uncertainty. Include minimal reproducible steps. A new implementation or a derivation can help locate a common assumption that both arithmetic tracks inherit. [Open a validation report](https://github.com/patrickiben/stellarator-mhd-cap/issues/new?template=validation.yml) or [browse existing reports](https://github.com/patrickiben/stellarator-mhd-cap/issues). Remove local paths and personal data from logs.
