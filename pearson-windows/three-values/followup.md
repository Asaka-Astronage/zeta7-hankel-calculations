# Can changing the endpoints give a positive three-value margin?

A second search for the window $\{\zeta(7),\zeta(9),\zeta(11)\}$ evaluated **5,092 distinct configurations satisfying $C\ge 0.5$**. All had negative numerical margins. The best normalized margin was **−0.52928910**, attained at the same endpoint configuration in both runs. The earlier full-precision search reached **−0.52908578**, which remains the better value. The scans give no global upper bound or conclusion about irrationality. [Earlier endpoint search and calibration](README.md) · [Endpoint data](followup-endpoints.csv.gz)

## What the two runs evaluated

We used the Pearson family in Davidson’s §2.6 with $h=4$ and $k=3$. The largest five endpoints equal $a$. The other eight endpoints are $b_1,\ldots,b_8$ in descending order, with $0\le b_i\le a$. The scale is $C=(5a+\sum_i b_i-5)/2$. Both runs maximized the numerical score $(P-A)/C^2$, where $P$ is the arithmetic coefficient and $A$ is the contour coefficient. Davidson’s §4 certificate covers the four-value window that also includes $\zeta(13)$. [Davidson’s preprint](https://arxiv.org/html/2612.06858v1) · [Numerical evaluator](eval_margin.py)

| Run or source | Recorded evaluations | With $C\ge0.5$ | Best eligible score |
|---|---:|---:|---:|
| CPU only | 1,770 | 1,770 | −0.52928910 |
| DeepSeek proposals plus background CPU search | 3,988 | 3,978 | −0.52928910 |
| Direct proposals in the assisted run | 1,861 | 1,851 | −0.54795814 |
| CPU perturbations of the best proposal from each batch function | 491 | 491 | −0.54347535 |
| Distinct configurations across both runs | 5,102 | 5,092 | −0.52928910 |

Both runs started from the same three configurations. Each CPU batch perturbed one randomly chosen coordinate of the current best point in each of 16 trials. The assisted run also requested five proposal functions in each of ten rounds. Each function could suggest up to 40 candidates. Its best evaluated candidate generated up to 12 one-coordinate perturbations. Of the 3,988 evaluations, three were starts, 1,633 came from the background CPU search, and 2,352 came from the proposal functions and their subsequent CPU perturbations. The CPU-only run lasted 45 min 03 s and the assisted run 52 min 23 s for the same nominal 45-minute budget. The runs shared 656 exact configurations. They do not measure a time-matched speedup.

The scale filter ran **before** rounding endpoints to four decimals and slopes to three. With the stored decimal coordinates, ten direct proposals have $C=0.49975$ and 27 configurations have $C=0.5$ exactly. The table applies the cutoff using exact decimal arithmetic. The archive retains the ten below-cutoff points so the counts can be reproduced. Their margins were also negative.

## A near-best configuration with equal spacing

The best direct proposal used $b_j=0.85-0.0425(j-1)$ for $j=1,\ldots,8$, $a=0.85$, and slope $\eta=1.35$. Raising only $a$ to 0.8634 gave the best polished proposal. Its score was **0.01418626 below** the best in this follow-up. The CPU winner instead had $a=0.8868$, $\eta=1.36$ and lower endpoints $(0.8276,0.8000,0.7449,0.7311,0.6823,0.6574,0.6145,0.5737)$.

The direct and polished proposals sampled $a$ between 0.4615 and 0.999 and slopes between 0.3 and 2.5. Of their 2,352 configurations, 2,309 fell outside the rectangle $0.85\le a\le0.9$, $1.1\le\eta\le1.5$. Of these, 2,299 met the scale cutoff, with a best score of −0.55289414. The search measured points inside and outside the rectangle. It did not establish the number of local maxima.

## Independent evaluations

For publication we recomputed the scores at three selected configurations with a finer mesh and with separately implemented contour and valuation routines. The CPU row is the common winner of both runs. These are pointwise checks of the signs. All three methods use floating point. In the earlier §4 calibration the absolute contour discrepancy was 0.19085, exceeding the two-sided tolerance of 0.05. [Calibration details](README.md#calibration-and-independent-checks) · [Independent contour](pilot_A.py) · [Independent valuations](pilot_P.py)

| Configuration | $C$ | Default score | Finer-mesh score | Independent score |
|---|---:|---:|---:|---:|
| CPU winner | 2.53275 | −0.5292891 | −0.5293188 | −0.5736810 |
| Direct equally spaced proposal | 2.43000 | −0.5479581 | −0.5430368 | −0.5909044 |
| Polished equally spaced proposal | 2.46350 | −0.5434754 | −0.5380247 | −0.5848984 |

The independent and finer-mesh arithmetic coefficients $P$ differed by at most 0.00481 on these points. Using the default mesh at the CPU winner gave $P=-25.39983$, versus −25.43408 independently. The corresponding contour coefficients were −22.00454 and −21.75401. The older three-point comparison in the first search covered different endpoints.

A separate arithmetic prototype failed its calibration and was withdrawn from use. The small-prime penalty $(2q+h+6)C\epsilon$ matched all three control values, but the integrated term failed. The first prototype divided $[\epsilon,C]$ into 300 prime-scale cells, stopping at $C$. The reference calculation includes the interval above $C$. Replaying the prototype gave the following values of $P$. A second discretization also gave −6.08463 for §3.3 with 300 prime-scale cells and 20 residue cells. Neither prototype supplied the arithmetic coefficient for this search. [Accepted control calculations](results.json.gz) · [Davidson, §§3.3–5](https://arxiv.org/html/2612.06858v1)

| Control | Small-prime penalty | Rejected prototype $P$ | Previously reproduced numerical $P$ |
|---|---:|---:|---:|
| §3.3 | 0.05876 | −7.87635 | −3.15488 |
| §4 | 0.03610 | −90.88795 | −11.48972 |
| §5 | 0.35438 | −138.57519 | −40.20749 |

## Reproduction and review

Grade C numerical exploration. The research lead checked the original two-run summary against its saved evaluations. For publication we checked all distinct configurations with the existing primary evaluator, regenerated the CPU-only trajectory of 461 batches from its seed using the recorded scores for feedback, and added the three independent evaluations above. No separate research review of these publication checks, ChatGPT research review, or Lean formalization is recorded.

Run from this directory. The summary and CPU trajectory use the Python standard library. The numerical replay and independent evaluations require NumPy 2.0 or later. An empty arm column in the compressed CSV means that the run did not evaluate that configuration. A label such as `proposal-01-3` denotes round 1, proposal function 3. The corresponding `polish` label denotes a CPU perturbation of the best point from that function. Each row supplies the endpoints, slope, scale and both coefficients. [Replay script](followup.py) · [CSV archive](followup-endpoints.csv.gz)

```sh
python followup.py summary
python followup.py cpu-path
OPENBLAS_NUM_THREADS=1 python followup.py replay --jobs 2
OPENBLAS_NUM_THREADS=1 python followup.py crosscheck
```
