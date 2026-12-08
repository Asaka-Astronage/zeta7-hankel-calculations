# Varying all five upper endpoints for ζ(7), ζ(9) and ζ(11)

Allowing the upper endpoints to vary independently produced a best normalized margin of **−0.52929564 among saved configurations with unequal upper endpoints**. The common starting point with equal upper endpoints scored −0.52928910. The previous full-precision equal-endpoint search remains ahead at −0.52908578. At the first two points the finer mesh reverses their order, giving −0.529219 for unequal endpoints and −0.529319 for the equal-endpoint seed. The finite search gives no certificate of optimality, a universal upper bound, or an irrationality result. [Earlier full-precision search](README.md) · [Equal-endpoint follow-up](followup.md)

Davidson defines Pearson weights for endpoints of varying sizes. In the applications of §2.6 he chooses the first $t$ equal. Here $h=4$, $t=h+1=5$, $k=3$ and $q=t+2k+2=13$. The five upper ratios $a_i$ and eight lower ratios $b_j$ are each sorted in descending order, with $0\le b_j\le\min_i a_i$, $\max_i a_i<1$. We evaluate the contour and arithmetic expressions with these individual endpoints. The search used $C=(\sum_i a_i+\sum_j b_j-5)/2\ge0.5$, slope $0.3\le\eta\le2.5$, and score $(P-A)/C^2$. Davidson’s four-value certificate uses different endpoints and includes ζ(13). [Davidson, §§2.5–2.6 and 4](https://arxiv.org/html/2612.06858v1) · [Evaluator](eval_margin.py)

## Which points the searches reached

| Search | Successful evaluations recorded | Best default-mesh score | Best with unequal upper endpoints |
|---|---:|---:|---:|
| CPU coordinate perturbations, including 45 seeds | 1,047 | −0.52928910 | −0.52929564 |
| DeepSeek proposals plus a background CPU search, including 25 seeds | 438 | −0.52928910 | −0.53029676 |
| Retry of three proposal functions and their local perturbations | 148 | −0.73095529 | −0.73095529 |
| Coordinate ascent from 40 random starts | 15,724 evaluations across 40 paths | −0.53345268 | −0.53345268 |

The CPU winner with unequal endpoints changed a single upper ratio from 0.8868 to 0.8869. The multistart search perturbed 14 coordinates, halving its step from 0.04 when a sweep found no improvement above $10^{-6}$. Its terminal scores ranged from −0.641983 to −0.533453. All 40 terminals had positive upper spread $\max_i a_i-\min_i a_i$, between 0.0006 and 0.0396. The reconstructed starting spreads ran from 0.0048 to 0.2578, correcting the preliminary report’s range of 0.6–0.98. The terminal spread was smaller than the starting spread in 37 of the 40 walks. The multistart winner had spread 0.0048. The paths sampled a neighborhood of equal upper endpoints without establishing that equality is a local maximum. [Coordinate search](multistart.py)

The assisted run recorded 280 successful direct proposals and 75 successful local perturbations of proposals. Their respective best scores were −0.54721202 and −0.54478459, both with equal upper endpoints. The best polished proposal with unequal upper endpoints scored −0.55063901 at spread 0.0053. The originally highlighted score of −0.55926578 was the best saved result at spread **at least 0.05**. Three proposal batches timed out during the original run. The retry contains 120 successful direct evaluations and 28 local perturbations, including one repeated point.

Counting shared configurations once, the original successful point records and the 40 saved ascent terminals cover 1,654 configurations. For publication we also evaluated the 75 distinct inputs with no saved successful score, giving **1,729 distinct configurations** with full numerical coefficients, including **677 with unequal upper endpoints**. All 1,729 scores were negative. The best of the 75 recovered scores was −0.52929752. The remaining intermediate ascent points are reproducible from their search paths. The 15,724 evaluations include the initial scores and repeated visits and cannot be added to 1,729 as a count of distinct points. [Inputs, coefficients and search membership](unequal-endpoints.json.gz)

## Correction to the independent valuation calculation

For scaled prime $u$, the contribution from the factorial normalization is
$$\nu(u)=\sum_{j=1}^{8}\left\lfloor\frac{2b_j}{u}\right\rfloor
       -2\sum_{i=1}^{5}\left\lfloor\frac{1-a_i}{u}\right\rfloor.$$
The main evaluator included every term throughout. An early independent check erroneously multiplied the floor for the largest upper endpoint by five. That substitution agrees with the formula when the five upper endpoints coincide. For the last two points of the original four-point check it produced apparent positive scores of **+0.102944 and +0.189683**. The corrected independent scores are **−0.604690 and −0.634298**. The independent routine now sums the five floors. [Primary valuation](margin.py) · [Corrected independent valuation](pilot_P.py)

| Configuration | Upper spread | Default score | Fine score | Independent score |
|---|---:|---:|---:|---:|
| Equal-endpoint control | 0 | −0.529347 | −0.529478 | −0.576748 |
| Best multistart terminal | 0.0048 | −0.533453 | −0.531001 | −0.579224 |
| Highlighted polished proposal | 0.0612 | −0.559266 | −0.555116 | −0.604690 |
| Unequal CPU seed | 0.0747 | −0.588630 | −0.584923 | −0.634298 |
| Best unequal CPU point | 0.0001 | −0.529296 | −0.529219 | −0.576417 |
| Best polished proposal | 0 | −0.544785 | −0.540725 | −0.588329 |
| Best unequal polished proposal | 0.0053 | −0.550639 | −0.545471 | −0.589114 |

The first four points are the original cross-check. There the largest absolute differences from the independent $P$ were 0.03304 on the default mesh and 0.00146 on the finer mesh. Independent $A$ estimates were 0.2711 to 0.3346 higher than the default values. In the previous four-value calibration the contour discrepancy exceeded the tolerance of 0.05. The last three rows were added at publication to check the actual winners of the indicated subsets. All seven comparisons are floating-point evaluations at individual points. [Independent contour calculation](pilot_A.py) · [Prior calibration](README.md#calibration-and-independent-checks)

## Reproduction and status

Grade C numerical study. The research lead compared the main evaluator with the independent contour and valuation implementations, detected the valuation error and repeated the comparison. The two positive scores from the defective version are withdrawn. For publication we regenerated all 40 seeded trajectories, reproduced their endpoints, scores and 15,724 counted evaluations, and re-evaluated the saved point records. The additions at publication have no separate research review. No ChatGPT research review or Lean formalization covers this search.

Use Python 3.10+ and NumPy 2.0+ from this directory. The archive has one entry per distinct configuration, with the run, source and original success flag for each observation. A point with only failed observations has a score reconstructed at publication. It also contains the 40 walks and the individual coefficients from the independent comparisons. The evaluator accepts either a scalar upper endpoint or a list of five. [Replay code](unequal_replay.py) · [Data](unequal-endpoints.json.gz)

```sh
python unequal_replay.py summary
OPENBLAS_NUM_THREADS=1 python unequal_replay.py points --jobs 2
OPENBLAS_NUM_THREADS=1 python unequal_replay.py independent
OPENBLAS_NUM_THREADS=1 python unequal_replay.py walks
```
