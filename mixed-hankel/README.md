# Mixed Hankel determinants at two places

All **1,912 distinct primitive mixed polynomials** in this finite search are irreducible of the prescribed degree. For each one, a product of a positive-degree Prévost-type component and a positive-degree Kilani component of the same total degree beats it strictly at both margins. None improves the real value of the selected single Fauzan determinant of the same degree. This gives a finite comparison for weights and parameters listed here. It does not give an inequality for every mixing parameter or an irrationality criterion for real $\zeta(7)$.

For a primitive integer polynomial $Q$, let $H=\log\sum_j|Q_j|$, $m_\infty=-\log|Q(\zeta(7))|$ and $m_2=v_2(Q(X_2))\log2-H$, where $X_2=(128/127)\zeta_2(7)$. Larger margins are better. The real margin is additive under multiplication, and the 2-adic margin is superadditive by Gauss's lemma and the coefficient norm inequality. The comparison therefore suffices if the **sum** of the margins of two components already beats the mixed point. A single determinant and an arbitrary product at the same total degree give different real benchmarks. [Prior controls and product correction](../half-pole-controls/README.md)

## What was counted

For $y=x^2=-t$, write $P_j$ for the half-integer Prévost moments and $K_j$ for the centered Kilani moments. Both are linear polynomials $u+vX$ with rational coefficients. A sum row is the primitive part of $\det[P_{i+j+s}+\lambda K_{i+j+s}]_{i,j<h}$. In a block row with parameter $r$, the first $r$ columns are $P_{i+j+s}$ for $j=0,\ldots,r-1$ and the other $h-r$ columns are $K_{i+j+s}$ for $j=0,\ldots,h-r-1$. Here $s=0,1$ and $2h-2+s\le3n$. The P0 kernel has constant numerator and odd pole indices $1,3,\ldots,2h-1$. NODES uses $(3n+1)/2$ such indices. K1 multiplies the numerator by $4(t+1)$.

| Degree | Distinct nonzero-$\lambda$ sums | Interior blocks | Blocks with $m_2>0$ | Smallest mixed $\log\lvert Q(\zeta(7))\rvert$, nats |
|---:|---:|---:|---:|---:|
| 5 | 313 | 4 | 0 | 121.50 |
| 8 | 814 | 21 | 0 | 307.79 |
| 11 | 258 | 10 | 0 | 559.62 |
| 14 | 116 | 13 | 1 | 911.03 |
| 16 | 212 | 15 | 1 | 1223.84 |
| 20 | 68 | 19 | 1 | 1814.75 |
| 24 | 26 | 23 | 1 | 2699.14 |
| **Total** | **1807** | **105** | **4** | |

The 12 sum scans recorded 1,816 nonzero parameters counting repeats. Nine block scans supplied the 105 interior points. Reconstructing the coefficients identifies all duplicates up to sign. The corresponding single pure K-factor beats all 1,807 distinct sum points and 19 of the block points at both margins. For example, at $n=5,h=8,\lambda=2^{-83},s=0$ the mixed P0 polynomial has $H=1460.60$, $H+m_\infty=223.34$, and $v_2(Q(X_2))\log2=840.79$ nats. Gain at both places relative to the height can coexist with loss to a product benchmark.

[All mixed parameters and measurements](mixed.csv.gz) · [610 component and control measurements](components.csv) · [Content by prime group for 56 kernel controls](kernel-contents.csv). Each mixed row records a rational parameter or P-column count, the height, the real log value, the exact valuation and record multiplicity. Empty valuations identify real-only controls with integer shifts. Content refers to the original rational normalization before taking the primitive polynomial. The columns separate 2, the combined primes 3, 5 and 7, the prime 127, other primes below 20000, and the remaining cofactor.

## The two evaluation points

For positive odd $m$, the Bernoulli expansion in the 2-adic Hurwitz formula gives
$$H_2(7,m,2)=\tfrac1{12}I((m+2t)^{-6})$$
with $I$ the Volkenborn integral. At $m=1$ this is Kilani's normalization of $\zeta_2(7)$. The translation identity $I(f(t+1))-I(f(t))=f'(0)$ shows that replacing $m$ by $m+2$ subtracts $m^{-7}$. In the real place, removing the first odd terms gives $\zeta(7,m/2)=127\zeta(7)-128\sum_{r<m,\ r\ {\rm odd}}r^{-7}$. Comparing the rational shifts identifies the multiplier $128/127$. The coefficient $\mu_e=(-1)^e B_{2e+2}\binom{2e+7}{5}/6$ has $v_2(\mu_e)\ge-2$ by von Staudt–Clausen. Thus the single-pole term with $(m/2)^{-2e-2}$ has valuation at least $2(e+1)-2$, uniformly in odd $m$. These identities supply the normalization and infinite-tail arguments for the preceding finite congruences. [Beukers, appendix](https://arxiv.org/abs/math/0603277) · [Kilani, preprint](https://zenodo.org/records/23058762) · [Prévost, Hurwitz remainder formulas](https://arxiv.org/abs/1709.05389)

## Corrections and limits

- In the tested Kilani real forms, all 252 leading principal minors have sign $(-1)^j$ at size $j$, for odd $1\le n\le17$, shifts 0 and 1, and $1\le j\le(3n+1)/2$. Sylvester's criterion gives negative definiteness in this range. The explanation attributing the small real savings to loss of definiteness is withdrawn. No general infinite moment representation has been established.
- The 156 tested pure odd-kernel configurations with numerators proportional to $\prod_{j\le J}(t+j^2)^\beta$ all have $m_2<0$. At degree 16 their best $m_2$ is $-995.2653159\ldots$ with $m_\infty=-1859.6539761\ldots$ at $(J,\beta)=(5,6)$. The degree-one T1 polynomial $224-127X$ instead has $v_2=9$ and $m_2=\log(512/351)>0$. The four positive mixed blocks are additional exceptions to the unrestricted statement.
- The formerly precision-limited valuations are 15485 for the $h=16,J=15,\beta=16$ pure P case, 14310 and 14399 for the two degree-25 Kilani factors at $n=17$, and 14877 and 14969 at degree 26. For the odd-pole P0 real controls, the deficits relative to the selected single Fauzan controls are 135.97, 685.07, 1085.25 and 1643.71 nats at degrees 8, 16, 20 and 24. Dividing by $h\log h$ gives 8.17, 15.44, 18.11 and 21.55. The E4 comparison at sizes 8, 16 and 20 drops one degree in each case. Its polynomial is still irreducible.
- The observed interval of 2-adic moment valuations at $n=11$ is 178–194. No general monotone trend of the real savings, height interpolation between block endpoints, or disjoint prime supports of the two determinants follows. At $n=5,h=8$, two interior heights are 783.43 and 793.48, above the endpoint heights 389.96 and 770.42. Real-root searches used selected rational approximants. The finite scan leaves other parameters open.

## Reproduction and review

From this directory run the following with Python 3, python-flint, mpmath and SymPy. The default command checks two examples and 35 controls. The full run reconstructs all 610 controls and 1,912 mixed polynomials, checks degree and irreducibility, and compares both margins to products and the real margin to reconstructed same-degree baselines. It also checks the three extra degree drops. The signs command encloses each leading minor directly.

~~~sh
python3 verify.py
python3 verify.py --all
python3 verify.py --signs
python3 residue.py --bits 17200
~~~

The verifier interpolates determinants of integer matrices, normalizes their contents and signs, and intersects allowed rational factor degrees across finite-field factorizations. At the real place it uses Arb balls for the polynomial and $\zeta(7)$. At the 2-adic place it computes $4\zeta_2(7)$ modulo $2^{17200}$ by splitting a Volkenborn integral into 32 residue classes. All comparison inequalities are strict interval or integer checks. [Polynomial and sign verifier](verify.py) · [2-adic residue calculation](residue.py) · [Fauzan baseline parameters](../kilani-two-places/baselines.csv)

Grade C finite study. A ChatGPT/Codex review accepted the finite claims after corrections, independently reconstructing coefficients, using a bounded Euler transform for the real value and verifying the modular comparisons. The release verifier uses Arb for a separate real evaluation and regenerated the tables' degrees, real values and valuations. No Lean formalization or external peer review is recorded. The Fauzan and Kilani works are cited as source constructions. [Fauzan, v1](https://doi.org/10.5281/zenodo.22826419) · [Kilani, v2](https://zenodo.org/records/23058762)

[Variable pole orders](../variable-pole-orders/README.md) compares 161 profiles with degree-matched controls, resolves four 2-adic valuations and checks how the residue contribution changes when the contour moves.
