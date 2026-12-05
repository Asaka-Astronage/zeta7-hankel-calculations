# Hesse's G46 kernel and finite pole truncations

Hesse's G46 construction concerns at least one irrational value among ζ(7), ζ(9), ζ(11) and ζ(13). To examine single-value variants, remove whole reflected pole blocks starting with the narrowest. Keep the five zero blocks unless indicated. Partial fractions of an order-$j$ pole contribute ζ($j+4$). Even orders cancel by reflection and the aggregate order-one coefficient vanishes. Thus a cap of 8, 6 or 4 leaves three, two or one possible zeta values, respectively. Exact moment coefficients at $n=1$ realize these counts. The admissible matrix height and the local arithmetic change with the block list. Hesse's original arithmetic certificate applies to its original family. [Hesse's paper and Lean project](https://github.com/janahesse580-star/odd-zeta-four-lean)

Let $D$ denote the determinant polynomial and $D=cP$ with $P$ primitive integral up to sign. The sum of the analytic term $\log|D|$ and the arithmetic term $-\log|c|$ is $\log|P|$. Switching from the monomial basis to Hesse's $E_i$ multiplies $D$ and $c$ by the same rational number $\prod_{i=1}^{h-1}(2/(2i)!)^2$. The primitive total stays fixed. The following entries are divided by $h^2$.

| $n$ | Pole cap | Zero blocks | $h$ | Zeta orders | Analytic, $E_i$ basis | Analytic, monomial basis | Arithmetic, monomial basis | Primitive total |
|---:|---:|---|---:|---|---:|---:|---:|---:|
| 1 | 10 (G46) | five | 70 | 7, 9, 11, 13 | −4.43969 | — | — | — |
| 1 | 8 | five | 55 | 7, 9, 11 | −3.41031 | — | — | — |
| 1 | 6 | five | 36 | 7, 9 | −1.89590 | — | — | — |
| 1 | 4 | five | 15 | 7 | +1.89571 | +5.5708 | +7.6700 | +13.241 |
| 1 | 4 | $(0,10)$ only | 42 | 7 | −2.80302 | +2.9880 | +0.12091 | +3.1089 |
| 2 | 4 | five | 30 | 7 | +2.37717 | — | — | — |

G46 itself gives $\log|D|/(3220n^2)=-6.7560506$ at $n=1$ in the $E_i$ basis. This denominator is specific to G46. The cap-four one-block estimate had a precision discrepancy at 3,000 and 6,000 digits. Evaluation of its exact polynomial at 12,000 and 24,000 digits now agrees at the precision displayed. These are finite numerical values, with exact rational moment and coefficient computations. None is an interval bound on a limiting irrationality criterion.

Run from the repository root with Python 3 and mpmath. The five pairs specify the positive and reflected zero blocks. The cap-four program reports both bases and computes the arithmetic term from the exact rational content. The original and capped determinants can also be evaluated by directly forming the moment matrix. This gives separate routes to the $n=1$ analytic term with all five blocks.

~~~sh
python3 code/g46_n1.py 1 6000
python3 code/g46_n1.py 1 3000 8
python3 code/g46_n1.py 1 3000 6
python3 code/g46_n1.py 1 3000 4
python3 code/g46_n1.py 2 6000 4
python3 code/cap4_total.py 1 '0,10;-1,10;-2,10;-3,11;-4,12' 1
python3 code/cap4_total.py 1 '0,10' 1 12000 24000
~~~

Grade C finite controls. The original results had internal mathematical and computational checks. The rerun distinguished the basis of the reported analytic terms and increased precision for the one-block evaluation. No ChatGPT review, Lean proof for the truncations or external peer review is recorded. [Direct determinant](code/g46_n1.py) · [Primitive polynomial](code/cap4_total.py) · [Reproduction values](results/hesse.txt)

[Finite kernel survey, determinant identities, signed-numerator counts and independent G46 controls](finite-kernel-survey/README.md) — exact polynomial calculations, numerical evaluations and corrected comparisons by degree.

[Eight- and ten-pole staircases, matched numerical controls and the function-field comparison](staircase-controls/README.md).
