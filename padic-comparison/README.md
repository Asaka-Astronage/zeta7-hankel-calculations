# A real evaluation of the 2-adic weight-five coefficients

The rational approximants of Lai, Sprang and Zudilin for $\zeta_2(5)$ give very different numerical errors at the real and 2-adic places. At $n=400$ their real residual divided by its zeta coefficient is about $0.987529121$. A weight-seven derivative of the same rational function also leaves large odd denominators. These are finite calculations on one family. A different Hankel construction for $\zeta_2(7)$ already appears in Kilani's preprint. [Lai–Sprang–Zudilin](https://arxiv.org/abs/2505.05005) · [Prior work on weight seven](prior-work.md)

## Weight five

Write $(t)_n=t(t+1)\cdots(t+n-1)$ and

$$
R_n(t)=\frac{2^{8n}(2t+n)(t+1/2)_n^4}{(t)_{n+1}^4},
\quad I_n=\sum_{m=0}^\infty R_n''(m+1/2)
=a_n+b_n(31/32)\zeta(5).
$$

The rational sequences $a_n=\rho_{n,0}$ and $b_n=\rho_{n,3}$ solve LSZ (1.1), with first two values $(0,-1024)$ and $(768,73728)$ respectively. The real ratio $I_n/b_n$ is about 0.987532163 at $n=50$, 0.987529852 at $n=100$, and 0.987529121 at $n=400$. Two inverse-power fits through $n=3200$ give $0.016994690954250756\ldots$ for the extrapolated limit of $-a_n/b_n$. Its identification and a rigorous error for the extrapolation remain open in this calculation.

At the 2-adic place take the rational approximation $\xi_{80}=-a_{80}/b_{80}$. Exact $v_2(a_n+b_n\xi_{80})$ at $n=20,40,70$ equals $315,635,1110$, respectively. A separate finite sum from LSZ (2.1), at level 18, agrees with $\xi_{80}$ to valuation 37. The analytic lower bound on the valuation of the true form is due to LSZ. The rational identity

$$
a_n b_{n+1}-a_{n+1}b_n=3\,2^{16n+18}/(n+1)^5
$$

was checked for $0\le n<80$, and their binomial sum for $b_n/768$ was checked through $n=30$. These tests distinguish exact rational checks from numerical evaluations of the real infinite series.

| $n$ | Direct numerical $I_n$ | $I_n/(b_n/768)$ |
|---:|---:|---:|
| 0 | 771.474249826667 | 771.474249827 |
| 4 | 415105781874.401 | 758.716749687 |
| 8 | $9.45333400607568\times10^{20}$ | 758.505770170 |
| 12 | $2.76182185478588\times10^{30}$ | 758.461003093 |

The independent evaluation differentiates $R_n$ and sums on the positive half-integers, checking the normalization against $b_2/768=14944$. The factor $(t+1/2)_n$ has no zeros on the positive half-integers where the real sum is evaluated. The real sums show no relative smallness over the tested range. The published 2-adic construction gains divisibility at its evaluation points. Beukers also relates $p$-adic Padé approximations to ones used by Prévost on the real side. A common rational construction can thus have different estimates at the two places. [Beukers](https://arxiv.org/abs/math/0603277)

## A weight-seven derivative test

Use the same $R_n(t)=\sum_{i,k}r_{i,k}/(t+k)^i$ but differentiate two more times. Put

$$
c_n=\sum_{i,k} i(i+1)(i+2)(i+3)r_{i,k}\sum_{l=1}^k(l-1/2)^{-i-4}.
$$

The formal real combination is $-c_n+120 b_n(127/128)\zeta(7)$. At $n=1$ it agrees with a direct sum of $R_n^{(4)}(m+1/2)$ to the displayed digits. The finite coefficient calculation checks the vanishing sums of the unwanted partial fractions through $n=40$. Let $\xi_{40}=c_{40}/(120 b_{40})$. Then $v_2(c_{30}-120 b_{30}\xi_{40})=459$ for this rational proxy.

At $n=10$ the primes strictly between $n$ and $2n$ in the reduced denominator of $c_n$ are $11,13,17,19$, each to the fourth power. At $n=39$ the measured height $\log(\mathrm{den}(c_n)\,120|b_n|)/n$ is 15.3022. For comparison the benchmark $16\log2$ is 11.0904. Even the hypothetical cost $8\log2+7$ of replacing the denominator by $\mathrm{lcm}(1,\ldots,n)^7$ exceeds this benchmark by 1.4548. This arithmetic comparison concerns the LSZ-derived trial family. Kilani uses different moments and cancellation at the determinant level.

## Reproduction and review

Use Python 3 with SymPy and mpmath. The following programs print their results and require no downloads.

- `python lsz_real_form.py` checks the recurrence by partial fractions, the determinant identity, the binomial sum, the real series for $n=0,1,2,3$ and the finite 2-adic tests. [Weight five](lsz_real_form.py)
- `python direct_sum.py` independently computes the real series for $0\le n\le12$ at 40 decimal digits. [Direct summation](direct_sum.py)
- `python weight_seven.py` computes the partial fractions through $n=40$, the finite height and valuation data, and the 8- and 9-point extrapolations. [Derivative and denominator calculation](weight_seven.py)

Grade C computation and literature correction. The real series was checked with a separate implementation. The 2-adic proxies and the weight-seven budget were reproduced from the same arithmetic implementation. There is no completed ChatGPT mathematical review or Lean formalization of these calculations. They give no irrationality conclusion for the classical $\zeta(7)$.

[Kilani’s Hankel polynomials at the real and 2-adic places](../kilani-two-places/README.md). The finite comparison supplies the parity factorization, all 20 same-degree controls and independent evaluations at selected points.
