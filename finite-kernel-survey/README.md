# Finite Hankel kernel survey for ζ(7) and ζ(5)

**For ζ(7), none of the tested full-degree single kernels or the tested block settings with $D>h$ beat the best Fauzan baseline on the corresponding grid.** Here $h$ is the matrix size, $D$ the dimension of the ambient polynomial space for the specified common block weight, and the quantity minimized is $\log|P(\zeta(s))|$ for the primitive integer polynomial. A degree drop changes the comparison substantially.

| $h$ | Single baseline | Full-degree single settings | Best single excess | Block settings with $D>h$ | Best block excess | Best sign-changing excess |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 172.7273 | 228 | +0.9508 | 472 | +28.4173 | +7.2020 |
| 20 | 310.0915 | 316 | +5.3542 | 489 | +30.0686 | +15.6006 |
| 24 | 464.3703 | 7 | +0.6382 | 463 | +34.2529 | +18.4934 |
| 28 | 645.8225 | 7 | +9.4216 | 321 | +59.6885 | +24.4873 |
| 32 | 922.1284 | 7 | +5.3263 | 13 | +60.2104 | — |

All excesses are in nats against each survey's own baseline. The single-kernel baseline uses $N\le\lfloor0.4h\rfloor$ and $\beta=2,\ldots,10$ for positive $N$ through $h=24$, then $N\le3$ and $\beta=4,\ldots,9$. The block survey uses 73 baseline settings per $(h,s)$, including $N=0$ and $1\le N\le8$, $2\le\beta\le10$. The larger sizes have selected subsets. The 14-family block survey has 5,614 records across both zeta orders. For ζ(7) the 1,766 records with $D>h$ represent 1,758 distinct family/setting identifiers because eight measurements were repeated at $h=28$. The block minimum at $h=32$ is based on thirteen settings. The single-kernel count uses the family scan and its extensions; the separate greedy-neighborhood experiment is also in the data.

At $h=20$ a shortened kernel has degree 15 and value 206.7179. It beats the same-size baseline by 103.37 nats but exceeds the degree-15 baseline of 150.72 by 55.99 nats. The previously proposed claim of no substantial improvement *at fixed size* therefore fails. At ζ(5), full-degree single kernels do beat the tested baseline in 14 and 4 settings at sizes 16 and 20. Five selected ζ(7) single-kernel polynomials were irreducible over $\mathbb Q$. The block factorization check comprised eight selected settings plus two baselines at each of the two orders, all with one rational irreducible factor of multiplicity one. [Block identities and proofs](block-identities.md)

## Fixed ratios and prime valuations

Six primary ζ(7) parameter series give 27 measurements with $20\le K\le50$. Their $\log|P|/K^2$ values are about 0.6721 to 0.91414. The dataset also includes 19 primary ζ(5) points and six auxiliary measurements. All 42 full-data estimates of the leading coefficient for ζ(7) were positive (0.8142 to 1.1020). For the four primary ζ(5) series, 27 of 28 were negative. On one four-point ζ(7) series, dropping one observation lets a three-parameter fit change sign. These fits measure sensitivity on a finite range. They do not establish the limiting coefficient or an irrationality result.

Primitive normalization uses exact rational content. Subtracting the local estimate from its prime valuation yields the residual in [the prime table](prime-bands.csv.gz). Among the 22 measurements at $\alpha=N/K=1/5,1/6$ in the $K/2<p\le K$ exception test, thirteen rows have an exceptional prime (three for ζ(7) and ten for ζ(5)). For $\alpha=1/10,1/8$ the largest weighted residuals in $K/3<p\le K/2$, divided by $K^2$, were 0.08544 for $(s,\beta)=(7,8)$ and 0.13423 for $(5,6)$, both at $(K,N)=(32,4)$. These values correct the earlier upper estimates of 0.054 and 0.10. Direct independent elimination at $(7,20,2,6)$ gives middle-band residual $5\log7$, and at $(7,30,3,6)$ gives $2\log11+\log13$, where the parameter order is $(s,K,N,\beta)$.

## Signed numerators and the G46 control

Of 12,944 full-degree main ζ(7) measurements, 6,285 have a numerator changing sign on $(0,\infty)$, determined by the existence of a positive real root of odd multiplicity. The remaining 6,659 have nonnegative weight, including 4,420 with an even-multiplicity interior root. The best even-double-root excesses in the tested family were +20.8, +38.4 and +44.9 nats at sizes 16, 20 and 24. The $h=28$ signed result covers a narrower scan. The data establish neither monotone normalized gaps nor a general lower bound.

For a monic degree-$h$ orthogonal polynomial $p_h$ and nonsingular $H_h(W)$, the classical Christoffel identity gives $H_h((t-m)W)=(-1)^hH_h(W)p_h(m)$. It follows by adjoining the evaluation row $(1,m,\ldots,m^h)$ to the moment determinant. For a fixed positive numerator, the measured real-side gains from a single integer zero against the $m=0$ comparator were about 2.9, 3.9 and 6.5 nats at sizes 16, 20 and 24. The choice of comparator matters. The primitive-content cancellation and the real-side value are separately observable; the observed correlations do not establish a cause. [Root data](christoffel-zeros.json)

For the existing G46 certificate, a separate calculation reproduced the exact factorial tail $3746/2415$ and the tabulated integer functions in all 2,124 small-prime chambers. The rational-tail approximation implemented here gives 0.049910587978 for the small band, alongside 0.049910587979 from the certificate calculation. Sampling its analytic field gives −6.155497, compared with Hesse's certified upper bound −6.110892. The sample includes only the tested points and supplies no new certified bound. [Hesse's pinned certificate](https://github.com/janahesse580-star/odd-zeta-four-lean/blob/3868d34bd7cbd19f9e3f24a0ab6f8711cc982aa7/g46/certificate.json) · [G46 context](../hesse.md)

## Reproduction and review

Use Python with SymPy, NumPy and mpmath. Run these commands from this directory. Row indices start at zero. Each determinant can be reconstructed from the compact final tables. The full sweeps can be expensive.

```sh
python reproduce.py summary
python reproduce.py single 0 999 1540
python reproduce.py blocks 0 397 681 1872 5417
python reproduce.py signed 0 2752 6058 9321
python reproduce.py fixed-ratios 0 22 23 24 27 32
python finite_fits.py
python prime_bands.py > prime-bands.csv
python verify_identities.py
python factors.py
curl -fL https://raw.githubusercontent.com/janahesse580-star/odd-zeta-four-lean/3868d34bd7cbd19f9e3f24a0ab6f8711cc982aa7/g46/certificate.json -o certificate.json
python g46_arithmetic.py certificate.json
python g46_field.py certificate.json
```

Use the program's `--all` switch with a table name for every row. Exact calculations cover rational coefficients, degree, content and polynomial identities. Signs and rankings at $\zeta(s)$ use numerical evaluation at increasing precision. Independent polynomial elimination and selected determinant evaluations were checked separately. For this release the table summaries, positive-root counts, fits, prime valuations, G46 controls 18 selected determinant records, and exact factorization of 29 selected polynomials (five single, twenty block, four signed) were rerun.

Grade C finite experiments and supporting paper identities. The single-kernel, block and fixed-ratio surveys received an independent ChatGPT mathematical review requiring the degree, counting and prime-band corrections applied here. The signed-numerator survey received a separate Claude Opus review and independent numerical checks. The G46 scripts are numerical and arithmetic reproductions of an external certificate. No new Lean proof or external referee report covers these surveys. Prior context includes Fauzan's kernel construction, work on Hankel determinants by Prévost, and the odd-zeta proof projects used as controls. [Fauzan](https://doi.org/10.5281/zenodo.22826419) · [Prévost](https://arxiv.org/abs/1709.05389) · [Romik's ζ(5) project](https://github.com/danromik/zeta5-irrationality)

[Eight- and ten-pole staircases, matched numerical controls and the function-field comparison](../staircase-controls/README.md).

The baseline in this survey ranges over individual kernels. Products enlarge the comparison set even at fixed degree. [Degree-eight square versus the degree-sixteen reference](../half-pole-controls/README.md)
