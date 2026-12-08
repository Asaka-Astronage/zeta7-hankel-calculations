# Hankel determinant calculations for odd zeta values

These experiments test how much analytic decay survives after clearing arithmetic denominators. For the single-scale Fauzan family, the corrected estimate for ζ(7) is **+0.8680 per $K^2$** at $(\beta,\alpha)=(6,9/80)$. A two-step numerator gives **+0.8549**. Both values are positive on the tested grid. For comparison, the ζ(5) control gives **−0.071** at $(6,3/40)$. No irrationality conclusion for ζ(7) follows from the calculations.

| Calculation | What is verified | Results |
|---|---|---|
| Arithmetic budget | Exact rational integration over the implemented finite intervals. All 17 rows of Fauzan's inner table and the published rational control constants agree. | [Arithmetic check](results/fauzan-check.txt) · [Derivation and domain](arithmetic.md) |
| Weighted equilibrium | Two implementations agree to the printed precision after correcting the external field. Potential maximization on a grid and the infinite tail are numerical. | [ζ(5)](results/scan_s5_fixed.txt) · [ζ(7)](results/scan_s7_fixed.txt) · [Additional grid](results/scan_s7_fixed2.txt) · [Edge](results/edge.txt) · [Steps](results/stair_s7.txt) |
| Primitive polynomial | Rational Hankel determinants, exact interpolation, denominator clearing and gcd. Evaluation at ζ(s) is multiprecision. | [K=40](results/primitive-K40.txt) · [Variation in N](results/finiteK_alpha.txt) · [One completed K=53 row](results/primitive-K53.txt) |
| Local valuations | Gauss valuation of the exact rational polynomial compared to the outer formula, prime by prime. | [K=40](results/prime_check_K40.txt) · [K=60](results/prime_check_K60.txt) · [Two removed residues](results/prime_check_delta2.txt) |
| Hesse-type kernels | Exact rational moment coefficients and finite determinant evaluations with basis and units recorded separately. | [Controls and reproduction](hesse.md) |

**Correction.** In the earlier scan the equilibrium routine used the reference $\alpha=3/40$ in parts of $V$ and $C^*$ when called with another $\alpha=N/K$. Its apparent ζ(7) balances near **+0.10** and **+0.084**, and the corresponding unusually negative ζ(5) estimates, are withdrawn. The corrected ζ(7) estimates for $\beta=8$ are +0.9215 at $3/40$, +1.1784 at $1/6$ and +1.4589 at $1/5$. The best observed grid value depends on the chosen numerators, mesh and tail approximation. The scans neither establish a global minimum nor rule out other constructions.

At $K=40$, $N=2,3,4,5,6$, the ζ(7) primitive balances for $\beta=8$ are +0.800110, +0.796483, +0.824036, +0.882793 and +0.956045. The corresponding ζ(5) controls for $\beta=6$ are −0.145212, −0.165706, −0.162549, −0.141742 and −0.111497. In both rows the observed minimum is at $N=3$. At $K=53$, the single completed ζ(7) case $(N,\beta)=(4,2)$ gives +0.934524. The precision check compares 4,000 and 7,000 decimal digits. No interval certificate for the transcendental evaluation accompanies these values.

## Reproduction

Run the commands from the repository root in Python 3 with NumPy, SciPy and mpmath. The rational integration itself uses only the standard library. The last two commands construct exact polynomials and can take longer. The first two arguments following the zeta order in the primitive calculation are the matrix parameter $K$ and the numerator cutoff $N$. The matrix size is $h=K-N$.

~~~sh
python3 code/arith_budget.py
python3 code/arith_budget.py 7 8 3/40 200
python3 code/scan.py 7 6 9/80,1/8
python3 code/stair.py 7 '1/20:6,3/20:4'
python3 code/inner_margin.py
python3 code/prime_check.py 7 40 3 8
python3 code/hankel_beta.py 7 53 4 2
~~~

## Sources and verification

Grade C computational notes. An independent internal mathematical review rederived the local formulas within the conditions in the arithmetic note, reproduced the control integrals and found the parameter error independently. Selected balances and primitive-polynomial evaluations were rerun for publication. The Hesse tests have a separate check described in their note. No ChatGPT review, Lean formalization of this package or external peer review is recorded. Public Lean results credited below belong to their respective authors.

Fauzan's ζ(5) calculation supplies the baseline, the local valuation formulas and the equilibrium functional. Romik's audit gives an independent comparison for adaptations to ζ(7). The ζ(7) outer integral and earlier single-zeta experiments already occur in the public work cited here. The finite extensions are measurements of these constructions, with no claim of priority. [Fauzan v1](https://doi.org/10.5281/zenodo.22826419) · [Romik's audit](https://github.com/danromik/zeta5-irrationality) · [Single-zeta calculations](https://github.com/lixiang90/Zeta-Irrationality-Research) · [Hesse's four-value result](https://github.com/janahesse580-star/odd-zeta-four-lean) · [Zudilin's earlier hypergeometric method](https://arxiv.org/abs/math/0206176)

[Generalized Hankel kernel controls](kernel-controls/README.md). Exact block-degeneracy and seven factorization checks, with a finite rounding grid and precision diagnostics for ζ(5) and ζ(7). Grade C.

[Finite kernel survey, determinant identities, signed-numerator counts and independent G46 controls](finite-kernel-survey/README.md) — exact polynomial calculations, numerical evaluations and corrected comparisons by degree.

[Eight- and ten-pole staircases, matched numerical controls and the function-field comparison](staircase-controls/README.md).

[Real and 2-adic evaluations of the LSZ coefficients, a weight-seven derivative test, and the correction on Kilani’s prior work](padic-comparison/README.md).

[Kilani’s Hankel polynomials at the real and 2-adic places](kilani-two-places/README.md). The finite comparison supplies the parity factorization, all 20 same-degree controls and independent evaluations at selected points.

[Odd half-lattice poles and products of same-degree controls](half-pole-controls/README.md). The weight-seven normalization check and the 517 real controls include the effect of multiplying lower-degree polynomials.

[Mixed determinants at two places](mixed-hankel/README.md) gives the Volkenborn normalization proof, all 1,912 mixed polynomials by their defining parameters, and the finite definiteness correction. [Abel–Plana and the residue term](abel-plana/README.md) compares the two parity blocks at odd sizes 3, 5 and 7.

[Variable pole orders](variable-pole-orders/README.md) compares 161 profiles with degree-matched controls, resolves four 2-adic valuations and checks how the residue contribution changes when the contour moves.

[Davidson’s Pearson family restricted to ζ(7)](pearson-windows/README.md) reports 335 single-value profiles, wider-window controls and a contour boundary term of rank at most the derivative order.

[The three-value Pearson window](pearson-windows/three-values/README.md) gives the negative margins for 442 endpoint configurations and the calibration against the four-value result. A [second endpoint search](pearson-windows/three-values/followup.md) found negative margins at all 5,092 distinct configurations meeting its scale cutoff.

[Varying the numerator zero order](variable-pole-orders/zero-orders/README.md) lowers the best observed normalized gap to 11.4667, recovers 67 random inputs and distinguishes irreducible parity factors from their product.

Allowing the five upper endpoints to vary independently gave a best recorded unequal-endpoint score of −0.52929564. Two apparent positive scores from an early independent valuation were withdrawn after correcting the factorial term. [Unequal endpoints, data and correction](pearson-windows/three-values/unequal.md)
