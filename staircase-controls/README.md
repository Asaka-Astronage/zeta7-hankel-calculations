# Eight- and ten-pole staircase comparisons

**Across 17 matched configurations, replacing ten pole blocks with eight increased the measured analytic-plus-arithmetic score in every pair.** Each pair has the same zero blocks, shift $U$ and summation start $S$. The score is per $N=HL$, where $L$ sets the pole width and $H$ is the height parameter. The pole count is a construction parameter. These are experiments on kernels for simultaneous odd-zeta forms.

| Choice of analytic term | Arithmetic convention | Minimum and maximum increase across the 17 pairs | Smallest offset above G46 over all 24 eight-pole profiles |
|---|---|---:|---:|
| Sampled, radius 0.003 | Unsigned | +0.94245 to +1.28912 | +1.05931 |
| Sampled, radius 0.003 | Signed | +0.90484 to +1.22181 | +0.83836 |
| Extrapolated | Unsigned | +0.94900 to +1.29114 | +1.05090 |
| Extrapolated | Signed | +0.91139 to +1.22329 | +0.82890 |

The exploratory report rounded the sampled +0.83836 to +0.84. The latter is a rounded observation, and using the extrapolated analytic value gives a smaller minimum. The signed and unsigned conventions use different arithmetic estimates. Neither gives a certified arithmetic bound for a general staircase. [Matched pairs](pairs.csv) · [42 final profiles](staircases.csv)

### How the comparison was made

For the analytic term $A$, place circles along the squared image of the given contour, optimize their nonnegative weights of total mass one, and sample the resulting potential on the contour and a terminal ray. The three radii are 0.012, 0.006 and 0.003. Extrapolation uses $2A_{0.003}-A_{0.006}$. The maximum is taken on a finite grid. At intermediate stages a different starting contour or a fixed first knot can change the answer. The [initial experiments](initial.csv) give the contour vertices and the three measurements for each run. The [final inputs](profiles.json) contain the configurations, contours, prime bands and recorded analytic terms. Circle arrays and intermediate optimization iterates can be regenerated.

The arithmetic term $C$ uses floor counts grouped by residue class in the normalized variable $P=p/n$. The unsigned convention takes the positive part of the relevant correction and the signed convention retains its sign. The small-prime contribution uses a separate sum over chambers. The factorial tail is $\sum_{jL<2H}(2H-jL)^2/(2jHL)$. The generalization of the floor rule is a proposed model. The corresponding integrals are evaluated numerically. At a grid density of 4,800 per unit log interval, the unsigned model gives 6.304625 for G46 (reference 6.048509), with 0.227198 of the excess in $(31,46]$. It gives 6.138436 for B40a (reference 6.140424). The 42-profile comparison uses the 1,200-point density. [Arithmetic evaluator](crude_c.py) · [Small-prime contribution](small_band_ref.py) · [G46 reference](../hesse.md) · [Five-value reference](https://doi.org/10.5281/zenodo.24530997)

At the G46 zeros and $U=18$, $A$ rises from −6.161530 to −3.515890 when the two extreme pole blocks are removed. The factorial tail falls from 1.551139 to 0.778850. For the eight-pole model the remaining arithmetic cost would need to be less than approximately 2.737 per $N$ for the measured total to become negative. Across all matched pairs the analytic loss ranges from 2.578 to 3.008, while the unsigned arithmetic saving ranges from 1.310 to 1.978. A separate implementation holds Hesse's measure and contour fixed. For zeros $(0,3)$ repeated five times and $U=18$, it gives −9.585526 versus −6.763884, a difference of 2.821642. The optimized measurements for that pair differ by about 2.90. [Fixed-measure implementation](fixed_measure.py) · [First-layer diagnostic](beta_proxy.py)

### Reproduction and status

Use Python 3 with NumPy and SciPy. From this directory run the following. The first command re-aggregates every pair. The next commands replay an initial contour and rebuild both terms for the selected configurations directly from the inputs. Other names in the table can be supplied to the same command. For the independent fixed-measure calculation use the pinned external certificate.

```sh
python check.py
python check.py --initial S8a_m0
python check.py --analytic --arithmetic S8a G46
python check.py --calibration G46 B40a
curl -fL https://raw.githubusercontent.com/janahesse580-star/odd-zeta-four-lean/3868d34bd7cbd19f9e3f24a0ab6f8711cc982aa7/g46/certificate.json -o certificate.json
python fixed_measure.py certificate.json G46_z3
python fixed_measure.py certificate.json S8k
```

Grade C finite numerical comparisons. A separate Claude Opus review of the design led to matched controls, retention of the zero contributions, and separate arithmetic conventions. The completed runs received independent numerical checks for selected analytic differences and calibration against two reference constructions. This release reran both terms for G46 and S8a and both fixed-measure controls above. There is no final ChatGPT mathematical review, new Lean certificate, global extremum, finite-form nonvanishing proof or new irrationality conclusion. The method and the certified four-value result belong to Hesse. [Hesse's four-value project](https://github.com/janahesse580-star/odd-zeta-four-lean) · [Related function-field comparison](function-field.md)
