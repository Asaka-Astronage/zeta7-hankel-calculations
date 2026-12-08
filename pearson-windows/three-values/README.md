# Three odd zeta values in Davidson’s Pearson family

All **442 distinct three-value endpoint and slope configurations** in the completed grid and local-search tables had a negative numerical margin for the window $\{\zeta(7),\zeta(9),\zeta(11)\}$. A positive margin is needed by the comparison of contour decay with prime divisibility. At $C\ge1.8$ the largest recorded three-value margin was **−2.15884**. The largest value of the scale-normalized margin was **−0.52909**. These are finite numerical results on a restricted family. They give no upper bound over all endpoints and no irrationality theorem.

Davidson's preprint supplies the Pearson construction and a certificate for the four-value window starting at seven. The earlier [single-value calculations](../README.md) evaluated primitive finite determinants directly. Here the outputs are approximations to the coefficients in the asymptotic estimates in §2.6 of the preprint. [Davidson, §§2.6 and 4](https://arxiv.org/html/2612.06858v1)

A [follow-up with CPU and model-proposed endpoints](followup.md) checked 5,092 distinct configurations with $C\ge0.5$. Both runs reached −0.52928910 on the default mesh. The −0.52908578 from this first study remains the largest normalized margin across the two studies.

## Endpoints, scale and results

For derivative order $h=4$ set $t=h+1$ and $q=t+2k+2$. The first $t$ endpoint ratios all equal $a$. The other $2k+2$ ratios are in $[0,a]$. Put $C=(\sum_i\alpha_i-t)/2$ and vary the contour slope $\eta$ in $[0.3,2.5]$ with $2C\ge0.1$. The value $k=3$ selects three consecutive odd zeta arguments, while $k=4$ retains 13 as well. With Davidson's normalization the margin $m=P-A$ is measured per $M^2$. Here $A$ estimates the real contour coefficient and $P$ estimates the arithmetic coefficient.

| Selection among saved configurations | $C$ | $m=P-A$ | $m/C^2$ |
|---|---:|---:|---:|
| Three values, best raw margin | 0.05001 | −0.19867 | −79.4480 |
| Three values, best raw at $C\ge1$ | 1.00100 | −1.42331 | −1.42047 |
| Three values, best raw at $C\ge1.8$ | 1.80187 | −2.15884 | −0.66493 |
| Three values, best normalized margin | 2.53292 | −3.39444 | −0.52909 |
| Four values, Davidson §4 endpoints, default mesh | 1.80500 | +0.26095 | +0.08010 |
| Four values, best of the four starts specifically targeting $C\ge1.8$ | 1.85570 | +0.34539 | +0.1003 |
| Four values, best raw across the completed tables | 2.45625 | +0.62877 | +0.10422 |
| Four values, best normalized margin | 2.24098 | +0.58144 | +0.11578 |

The four-value result +0.34539 belongs to the search that specifically targeted $C\ge1.8$. The +0.62877 result from another search also satisfies that constraint. Comparing +0.34539 with −2.15884 gives a difference of 2.50423 at **different** scales. As a publication check we shifted all lower endpoints in each of these two configurations by the same amount within that configuration, keeping its slope and upper endpoints fixed. At exactly $C=1.805$, the default-grid margins were −2.17094 and +0.27184, a difference of **2.44277**. On the finer grid they were −2.16018 and +0.29624, a difference of **2.45642**. These two evaluations compare specific points without reoptimizing. Neither difference is a universal cost of dropping a zeta value. [Full endpoints, scales, search starts and scores](results.json.gz)

The archive includes 121 local-search endpoints and 714 grid evaluations across both windows. The 442 three-value points are distinct. The four-value tables have 393 rows covering 389 distinct points. The optimized three-value search included 68 starts for $m/C^2$. The raw-margin search reaches the lower scale cutoff. Configurations outside this family, including unequal top endpoints, were not covered. [Local search](search.py)

## Calibration and independent checks

For $A$, at each mass knot the code minimizes a maximum on a sampled contour over nonnegative center weights of sum one. It evaluates the chosen weights again on a finer mesh and a tail mesh out to $y=60$. The default uses 108 centers, 42 mass knots and 700 initial contour samples. For $P$, at each scaled prime $u$ it partitions the residue coordinate at the floor-function changes, optimizes over the integer price, then integrates over $u$ by a midpoint rule. The small-prime penalty is $(2q+h+6)C\epsilon$. The default for the three-value search is $\epsilon=1/2000$. Both computations use floating point without outward rounding. [Evaluator](margin.py) · [Contour-cell check](cellcheck.py)

* At the §4 endpoints, the calibration mesh gave $P=-11.48972$, compared with the preprint's −11.52000. It gave $A=-11.74792$, compared with −11.55707. **The absolute discrepancy for $A$ was 0.19085, exceeding the two-sided calibration tolerance of 0.05.** The contour-cell estimate was −11.73871. The changes of grid and center count do not identify the cause of the difference. The preprint's certified margin is +0.03706678. No certificate for a larger margin was obtained.
* The one-sided calibration checks for §§3.3 and 5 passed, as did the specified comparisons with finite-size fits where available. The single-value control gave $m\approx-1.322$. Finite-size fits do not certify the asymptotic coefficients.
* Two independent implementations evaluated $P$ at three common configurations with differences at most 0.006. Their real-side $A$ values differed by 0.089–0.155. At the rounded high-scale three-value point their margins were −2.1648 and −2.3188. Independent estimates also gave negative margins at the interpolated three-value endpoints. This comparison tests sign and numerical scale at those points. [Independent contour calculation](pilot_A.py) · [Independent valuation calculation](pilot_P.py)

Grade C numerical study. A separate Claude audit checked the calibration design, and a second implementation supplied the three pointwise comparisons. The preparation of this release included re-evaluating all search and grid endpoints, 16 calibration rows, seven refined configurations and the independent comparisons. The two equal-scale configurations added at publication have no separate research review. No ChatGPT research review or Lean formalization covers this scan.

Use Python 3.10+ with NumPy 2.0+ from this directory. The independent calculation takes longer than a single endpoint evaluation. Limit numerical-library threads when using multiple workers.

```sh
python eval_margin.py '{"h":4,"k":3,"A1":0.67,"lower":[0.63,0.60,0.57,0.54,0.51,0.48,0.45,0.42],"eta":0.6}'
OPENBLAS_NUM_THREADS=1 python replay.py --jobs 2
```

The evaluator also accepts one JSON object per input line. Use `"mode": "fine"` for the finer mesh. The rows in `matched_scale` record the individual endpoint shifts. [Command-line evaluator](eval_margin.py) · [Archive replay](replay.py)

Allowing the five upper endpoints to vary independently gave a best recorded unequal-endpoint score of −0.52929564. Two apparent positive scores from an early independent valuation were withdrawn after correcting the factorial term. [Unequal endpoints, data and correction](unequal.md)
