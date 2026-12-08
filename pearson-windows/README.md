# Restricting Davidson’s Pearson construction to ζ(7)

With all poles outside the summation range, **none of the 335 tested single-value configurations produced a small primitive polynomial at ζ(7)**. The leading minors had degrees 2 through 28, and $\log|Q(\zeta(7))|/b^2$ ranged from **+0.8631 to +4.7362**. All 335 logarithms exceeded the finite Fauzan control of the same degree, by 603.28 to 12,804.40 nats. The best normalized gap among degrees at least 8 was 31.8760 times $d\log d$. These observations cover the recorded endpoints and minor choices. They give no asymptotic obstruction or irrationality result for ζ(7).

Davidson's preprint gives a Pearson construction and a reported certificate for at least one irrational value in the window $\{7,9,11,13\}$. The study here applies its functional to smaller windows and tabulates finite determinants, including cases outside the preprint's irrationality theorems. [Davidson, §§2.5–2.6 and 4](https://arxiv.org/html/2612.06858v1) · [Degree-matched Fauzan controls](../variable-pole-orders/fauzan-controls.json)

## What was computed

Set $D_a(x)=\prod_{j=-a}^a(x+j)$, $t=h+1$, $q=t+2k+2$, and $\beta=\sum_i a_i-tb$. Use even $h$, integer endpoints $0\le a_i\le b$ and $\beta\ge h+2$. The individual order vectors are included. For a rational scalar $c\ne0$ define
$$w(x)=c\,\frac{2xD_b(x)^t}{\prod_{i=1}^qD_{a_i}(x)},\qquad F_h(P)=\sum_{m=b+1}^\infty [u^h]w(m+u)P((m+u)^2).$$
All poles are integers in $[-b,b]$. For $\deg P\le\beta+k-1$, the rational function $w(x)P(x^2)$ decays at least cubically at infinity. Reflection pairs the coefficients at opposite poles and kills the total coefficient $B_\ell$ for even Laurent orders. The coefficient $B_1$ vanishes by the residue at infinity. At $k=1$, pole orders are at most 4, leaving Davidson's formula
$$F_h(P)=C_h(P)+\binom{h+2}{h}B_3(P)\,\zeta(h+3)$$
with rational $C_h,B_3$. At $h=4$ this is a rational linear form in ζ(7) alone.

The matrix uses $N=\lfloor\beta/2\rfloor+1$, $\kappa=\lfloor(h+k+1)/2\rfloor$, $K=N-\kappa$, and $E_0=1$, $E_i(Y)=2\prod_{j=0}^{i-1}(Y-j^2)/(2i)!$ for $i>0$. We compute $K$-rowed minors of $F_h(E_iE_j)$ as polynomials in the target values. Clearing denominators and dividing by coefficient gcd gives primitive $Q$, up to sign. The primitive polynomial for the leading block is also obtained in the monomial basis, since the two bases there are related by an invertible triangular matrix. The factorial factors matter for the content and the unnormalized determinant.

| Experiment | Coverage | Result for the leading minor |
|---|---|---|
| $h=4,k=1$, five named endpoint families | 35 distinct profiles, seven scales each, $b\le100$ | $\log|Q|/b^2$ from +1.0452 to +4.6411 |
| $h=4,k=1$, random endpoints | 300 distinct profiles at $b=30$ | +0.8631 to +4.7362 |
| $h=2,k=1$, single ζ(5) control | 14 profiles | +0.6125 to +1.2212 |
| $h=2,k=2$, two-variable control | $b=10,15,20,25$ | −0.6585, −0.6752, −0.5368, −0.7607, rounded |
| $h=4,k=2$, interpolated two-variable minors | $b=20,25,30,35,40$ | +2.0118 to +2.1848 |
| $h=4,k=3$, interpolated three-variable minors | $b=10,12,14$ | +1.3815 to +1.6765 |

The $\{5,7\}$ calibration changes the derivative order as well as the window width. Comparisons at fixed $h=4$ keep the derivative order fixed and still change the endpoint configuration and minor size. For $k=4$ the archive gives the unnormalized determinant, with no computed primitive multivariate polynomial. Comparing a finite one-variable fit near +1.22 with Davidson's four-value asymptotic margin 0.03706678 illustrates scale. Their difference is **not a proved lower bound on the cost of narrowing the window**. The split into $\log|\Delta|$ and log content depends on the normalization in (2.21). Their difference $\log|Q|$ is invariant under nonzero rational scalar normalization.

For the named family adapted from §4, fitting $\log|Q|=a b^2+e b\log b$ gives $a\approx1.22$ with a leave-one-out range of about 1.14 to 1.28. This is a seven-point fit. The archive includes both leading and trailing minors where measured, full endpoint lists, coefficient norms, content, polynomial degree and the reported real values. [Finite computations](results.json.gz) · [Refit the named families](fits.py)

## A low-rank boundary term

Put $c_0=b+1/2$, $f(x)=w(x)P(x^2)$ and $g=f^{(h)}/h!$. Half-integer Abel–Plana summation gives
$$F_h(P)=-\frac{f^{(h-1)}(c_0)}{h!}
+2\int_0^\infty\frac{\operatorname{Im}g(c_0+iy)}{e^{2\pi y}+1}\,dy.$$
The contour lies to the right of every pole. Its rational boundary term depends only on the derivatives of $P$ through order $h-1$ at $c_0^2$, so its Hankel rank is at most $h$. At the four measured points the boundary ranks were 4, 4, 4 and 2, attaining that bound. The absolute changes in the log determinant when omitting this term were about 0.74, 5.18, 6.00 and 0.15 nats. The last case changes determinant sign. Refined quadrature of three test monomials at the three larger points gave normalized residuals at most $1.75\times10^{-9}$. The integral evaluation is numerical. This decomposition gives a comparison with the half-integer-pole family. Pole location alone did not ensure small real values in the single-value tests. [Contour integrals](ap.py) · [Refined quadrature](ap_check.py) · [Earlier contour comparison](../abel-plana/README.md)

## Verification

Grade C computational study. A separate Claude/Opus audit found a missing factorial normalization in a pilot implementation, corrected before the final tables. A separate rational Laurent expansion, interpolation in the monomial basis and direct series check reproduced the §4-type row at $b=40$. It gives $d=8$, $H=4171.1$ and $\log|Q(\zeta(7))|=1881.4708$. For $P(Y)=Y^3$, the direct sum and the partial-fraction calculation agree to 25 displayed digits. The preflight checks compare 20 direct moment sums, exact parity cancellation in seven configurations and coprime minors at 23 matrix sizes, and reproduce the degree-16 Fauzan control. [Independent minor](independent_minor.py) · [Moment and rank checks](gate.py)

The release replay uses exact integer determinant samples and rational interpolation, and evaluates the resulting primitive polynomials with Arb enclosures. The recorded high-dimensional window determinants without primitive interpolation are reconstructed as interval determinants. The rank, numerical logarithms and normalization convention are reported separately. No ChatGPT research review or new Lean formalization covers these finite scans. Davidson's Lean certificates concern his own constructions and were not replayed here.

Use Python 3.10+ with python-flint, mpmath, NumPy and SymPy. Run from this directory.

```sh
python replay.py
python gate.py
python fits.py
python independent_minor.py
python ap.py
python ap_check.py
python evaluate.py '{"h":4,"b":30,"a":[20,20,20,20,20,19,18,17,16],"minor":"lead"}'
```

The single-window evaluator accepts leading, trailing or pivot-selected minors. Use `"minor": "pivot"` to obtain the row and column indices selected at $X=7/3$. [Evaluator](evaluate.py) · [Exact moment and polynomial routines](pearson.py) · [Variable-width calculations](window.py)

## Earlier results and scope

Fauzan and Davidson use positivity to obtain nonvanishing and additional estimates to bound the real size. Reflection cancellation of even weights is classical in well-poised zeta forms. Calegari, Dimitrov and Tang and Lai, Sprang and Zudilin discuss how the disappearance of even 2-adic values affects real analogues. The literature comparison found these qualitative precedents. It did not identify the specific Kilani contour calculation or the degree-matched two-place tables among the works examined. This is a bounded literature comparison. No priority or uniqueness claim follows. [Fauzan](https://doi.org/10.5281/zenodo.22826419) · [Fischler's survey](https://numdam.org/item/SB_2002-2003__45__27_0/) · [Calegari–Dimitrov–Tang](https://arxiv.org/abs/2510.04156) · [Lai–Sprang–Zudilin](https://arxiv.org/abs/2505.05005) · [Kilani two-place comparison](../kilani-two-places/README.md)

The [three-value asymptotic calculation](three-values/README.md) compares the arithmetic and contour coefficients for the windows starting at seven and records the failed two-sided contour calibration.
