# Kilani’s Hankel polynomials at the real and 2-adic places

For 20 measured pairs $(n,K)$, the primitive real polynomial obtained from Kilani’s weight has degree $K$. In every case its $\log |Q(\zeta(7))|$ exceeds that of an explicitly computed polynomial of the same degree from the Fauzan family. The smallest gap is $32.45754$ nats at $(1,2)$ and the largest is $6703.80005$ at $(11,34)$. Many of those same polynomials have substantial 2-adic divisibility. These comparisons concern the indicated finite grid. Kilani’s preprint treats 2-adic irrationality, and later work by Lai cites that claim. The argument for irrationality in that preprint has not been independently audited here. [All 20 comparisons](comparisons.csv) · [Kilani](https://zenodo.org/records/23058762) · [Lai](https://arxiv.org/html/2610.06838v2) · [Fauzan](https://doi.org/10.5281/zenodo.22826419)

## One polynomial with two evaluation points

Let $(t)_n$ be the rising factorial. For positive odd $n$ use
$$
W_n(t)=(2t+n)\frac{[(t+1/2)_n]^6}{\prod_{k=-n}^{2n}(t+k)^4},\qquad
G(t)=P(t+n/2)W_n(t).
$$
For $\deg P\le2K-2$ and $K\le3n+1$, Kilani’s moment, the Volkenborn integral of $G'''(t+1/2)$, is $b(P)+a(P)\zeta_2(7)$. The same rational coefficients have the following real evaluation:
$$
L_\pm(P)=-\tfrac12\left(\sum_{l\ge0}-\sum_{l\le-1}\right)G^{(4)}(l+1/2)
=b(P)+\tfrac{127}{128}a(P)\zeta(7).
$$
To see the conversion, expand $G=\sum_{k,i}r_{k,i}(t+k)^{-i}$, $1\le i\le4$. Four derivatives contribute the factor $i(i+1)(i+2)(i+3)$. For each exponent $M=i+4$, shift the two half-integer sums to the origin. The tails cancel for even $M$. For odd $M$ their difference contributes $2(2^M-1)\zeta(M)$ before the outside factor. The coefficient of $\zeta(5)$ vanishes because $\sum_k r_{k,1}=0$ by decay at infinity. The remaining finite shifts give the rational term $b(P)$ in Kilani’s Lemma 2.1. At order seven the odd-integer sum supplies 127 in place of the 2-adic normalization factor 128. Both the finite shifts and the direct half-integer series have executable checks. [Rational moments](moments.py) · [Half-integer sums](half_integer_sums.py)

Write $\mu_m(Y)=b(x^m)+a(x^m)Y$ and $\Delta_K(Y)=\det(\mu_{i+j}(Y))_{0\le i,j<K}$. Clear denominators and remove the common coefficient factor by writing
$$\Delta_K(127X/128)=cQ(X),\qquad Q\in\mathbb Z[X]\text{ primitive},\quad c>0.$$
The corresponding 2-adic point is $X_2=(128/127)\zeta_2(7)$. All logs in the comparison are natural. We use $H=\log\sum_i|Q_i|$, $S_\infty=H-\log|Q(\zeta(7))|$, $S_2=v_2(Q(X_2))\log2$ and $m_2=S_2-H$. The determinant valuation includes the rational content: $v_2(\Delta_K(\zeta_2(7)))=v_2(c)+v_2(Q(X_2))$. Changing the polynomial variable affects the primitive height and valuation separately. The accompanying budgets give both normalizations, the two factors and the contributions from the rational content. [Detailed budgets](budgets.json)

**Factorization.** In the centered coordinate $x=t+n/2$ the weight is odd. For odd $m$, $G=x^mW_n$ is even in $x$. At opposite poles the order-three Laurent coefficients cancel, so $a(x^m)=0$. Reflection in $x$ cancels the two real tails, leaving half the sum of $G^{(4)}$ at the $n$ central half-integer arguments $t=-1/2-j$, $0\le j<n$. Each is a zero of multiplicity at least six, hence $b(x^m)=0$. The 2-adic reflection gives the same cancellation: for $F(t)=G'''(t+1/2)$ one has $F(-t)=-F(t-(n+1))$. Volkenborn reflection and translation leave the central fourth derivatives after cancellation of the two endpoints. Thus the odd moments vanish as polynomials in $Y$.

Put $\nu_j=\mu_{2j}$. The same even–odd permutation on both axes of the moment matrix gives $\Delta_K=\det A\det B$, with $A=(\nu_{i+j})$ of size $\lceil K/2\rceil$ and $B=(\nu_{i+j+1})$ of size $\lfloor K/2\rfloor$. The product has positive permutation sign. All 20 full polynomials and their two blocks have their maximum possible degrees on this grid. Each factor also has a larger real log absolute value than the listed same-degree control. [Rational determinant calculation](evaluate.py) · [Factor columns](comparisons.csv)

## Scope of the numerical comparisons

| $n$ | $K=3n+1$ | Gap from the real control (nats) | Gap divided by $K\log K$ | $(S_2-S_\infty)/(n^2\log 2)$ |
|---:|---:|---:|---:|---:|
| 5 | 16 | 1368.59 | 30.85 | 97.62 |
| 7 | 22 | 2677.49 | 39.37 | 100.09 |
| 9 | 28 | 4455.39 | 47.75 | 100.25 |
| 11 | 34 | 6703.80 | 55.91 | 101.47 |

The often-rounded range **31–56** applies to these four endpoints. Over all 20 cases the gap divided by $K\log K$ ranges from **10.52** at $(1,4)$ to **94.32** at $(11,16)$. The full-grid $S_\infty$ ranges from **0.01106336** at $(3,4)$ to **21.03296932** at $(11,34)$. A proposed fixed sign threshold for $m_2$ also fails: $m_2=+15.65$ at $(11,24)$ and $+55.13$ at $(7,16)$, with $K/n=2.18$ and $2.29$ respectively. These finite calculations give neither an asymptotic comparison nor an irrationality conclusion for real $\zeta(7)$. [Full grid](comparisons.csv)

The comparison uses the best measured controls on the grids specified in the program. At degrees 1 and 2 the sweep $0\le N\le3$, $2\le\beta\le9$ gives $0.02473928$ and $-0.73105701$ respectively at $N=0$ (all $\beta$ tie). Degree 22 was checked on $0\le N\le8$, $2\le\beta\le12$, giving $380.09959828$. The larger-degree review at $h=34$ checked 15 nearby controls: $N=0$ with $\beta=2,3,4$ and $N=1,2,4$ with $\beta=5,6,7,9$. It reproduced $1052.64110928$ at $(1,6)$. These are finite searches with no optimality claim over the full family. [18 controls](baselines.csv) · [All search ranges](baselines.py)

One earlier reading replaced the sixth power in $W_n$ with the single rising factorial $(t+1/2)_{6n}$. It changes the moments and generally destroys the even–odd splitting. Nine recalculated rows with this numerator are retained solely as a sensitivity test. [Altered-numerator table](numerator-control.csv) · [Original numerator in Kilani](https://zenodo.org/records/23058762)

For the full determinant the measured $v_2(\Delta_K)$ exceeds the numerical value of Kilani’s Theorem 4.1 lower bound on the 20 selected cases. Relative to the simpler sum $2\sum_{i=0}^{K-1}v_2(i!)+4K(3n+1)+6K v_2(n!)$, the differences range from $-184$ to $+48$ bits. The budgets distinguish those two comparisons. Trial division fully resolves the rational content on these rows. Comparing the size of each even moment to the sum of the absolute sizes of its two terms at $(3,10),(5,16),(7,22)$ provides a further real cancellation check. [Per-row arithmetic](budgets.json) · [Cancellation calculation](cancellation.py)

The same-degree gaps above compare single determinant controls. The square of the degree-eight Fauzan control has real log absolute value $61.30127788$, below the degree-sixteen single control $172.72725993$. [Product comparison and odd half-lattice pole checks](../half-pole-controls/README.md)

## Reproduction and verification

Use Python 3 with mpmath and SymPy and keep the repository layout for the shared determinant routine. In this directory the following commands reconstruct all 29 rational determinants, both CSV tables and the per-polynomial metrics. The trials use exact rational interpolation, modular arithmetic and increasing-precision real evaluations. The real log values have numerical precision checks and no interval certificates.

~~~sh
python3 baselines.py > controls.csv
python3 reproduce.py > rows.jsonl
python3 table.py pow6 < rows.jsonl > canonical.csv
python3 table.py poch6n < rows.jsonl > altered.csv
python3 polynomial.py 5 16 --block A
python3 half_integer_sums.py
python3 moment_residues.py
python3 independent_real.py
python3 independent_padic.py 3 10 1600 850
python3 independent_padic.py 5 16 3600 2000
python3 independent_padic.py 7 22 6000 3300
python3 check_residue.py 14000
~~~

Compare the three CSV outputs with the published tables. To search the full finite control grid for a degree use, for example, `python3 baselines.py 22 --sweep`. The modular calculation uses a stored 14,000-bit-parameter Mahler integral residue. The final command regenerates it from finite differences. Working precision exceeds every reported valuation. [Integral residue](integral-residue.json) · [Regeneration](check_residue.py) · [Momentwise real cancellation diagnostics](cancellation.py)

**Verification stage.** Grade C finite computations with a paper derivation of the real functional and parity factorization. A separate Claude Opus mathematical review accepted the calculation with corrections to the numerator, normalization, signs and scope. The real check independently constructed the rational moments at $(5,16),(7,20),(7,22)$ and recomputed the primitive real values. Separate 2-adic code used direct Mahler integration and rational-interpolation evaluation at $(3,10),(5,16),(7,22)$, recovering determinant valuations $525,1460,2884$ and primitive valuations $871,2452,4920$. All 20 canonical and nine altered-numerator records were regenerated for publication and matched their archived metrics. No ChatGPT review, new Lean formalization or external peer review is recorded. [Independent real check](independent_real.py) · [Independent 2-adic check](independent_padic.py) · [Background and prior work](../padic-comparison/prior-work.md)

[Mixed determinants at two places](../mixed-hankel/README.md) gives the Volkenborn normalization proof, all 1,912 mixed polynomials by their defining parameters, and the finite definiteness correction. [Abel–Plana and the residue term](../abel-plana/README.md) compares the two parity blocks at odd sizes 3, 5 and 7.
