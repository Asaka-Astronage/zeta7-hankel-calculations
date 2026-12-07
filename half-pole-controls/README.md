# Which half-lattice pole controls admit a 2-adic comparison?

The previous same-degree comparisons used single Hankel determinants. Two corrections matter when reading them. First, squaring the degree-eight Fauzan control gives a primitive degree-sixteen polynomial with real log absolute value $61.30127788$, below the listed single degree-sixteen control $172.72725993$. Second, the real weight-seven control with poles indexed by $1,\ldots,16$ uses eight integer shifts. Its real log absolute value $238.31095016$ cannot be used as the odd-pole 2-adic endpoint. Replacing its shifts by $1/2,3/2,\ldots,31/2$ gives $857.79471983$. [Fauzan](https://doi.org/10.5281/zenodo.22826419) · [Earlier controls](../kilani-two-places/baselines.csv) · [Recomputed pole controls](real-controls.csv)

## Common evaluation at odd pole indices

Write $a=m/2$ for a positive odd integer $m$. The pole of the rational kernel in $t$ is $-a^2$. The real value of $1/(t+a^2)$ under the Prévost moment functional at weight seven is
$$
S_{\infty}(a)=a^6\zeta(7,a)-\frac16-\frac1{2a}.
$$
Separating the odd integers in the Hurwitz sum gives $\zeta(7,m/2)=127\zeta(7)-128\sum_{1\le r<m,\ r\text{ odd}}r^{-7}$. For $R_m=\sum_{1\le r<m,\ r\text{ odd}}r^{-7}$ this yields
$$
S_{\infty}(m/2)=2m^6\left(\frac{127}{128}\zeta(7)-R_m\right)-\frac16-\frac1m .
$$
Prévost’s Theorem 1 supplies the real integral representation. [Prévost](https://arxiv.org/abs/1709.05389)

The terms of the Bernoulli expansion with indices $2k\ge2$ give
$$
\sum_{k\ge1} B_{2k}\frac{\binom{2k+5}{6}}{2k}\,a^{-2k}.
$$
At an odd $m$, $v_2(a^{-2k})=2k$, and $v_2(B_{2k})=-1$. The rational coefficient after the Bernoulli factor is $(2k+1)\cdots(2k+5)/720$, of valuation at least $-1$. The series therefore converges in $\mathbb Q_2$. When $m$ is even, $a$ is an integer. Along $2k$ divisible by eight the product has valuation three, so the full coefficient has valuation $-2$ before multiplication by $a^{-2k}$. In that case the terms fail to vanish 2-adically.

In Beukers’s partial $p$-adic zeta notation, use $F=2$ and residue class $m$. The even branch interpolates the classical odd-residue partial sums at the negative odd integers. At $s=7$ the sixth power of the Teichmüller sign is one. Removing the odd positive terms below $m$ gives the shift $H_2(7,m,2)=H_2(7,1,2)-R_m$. The $j=0,1$ Bernoulli terms contribute $1/6+1/m$ in this scaling. Consequently the 2-adic sum has the corresponding expression
$$
S_{2}(m/2)=2m^6\big(H_2(7,1,2)-R_m\big)-\frac16-\frac1m .
$$
The finite comparison checks the identification of $H_2(7,1,2)$ with the normalization $\int_{\mathbb Z_2}(2t+1)^{-6}\,dt/12$ used in the Kilani calculations. The analytic identification of the two normalizations has not been independently proved in this note. [Beukers, §5 and Appendix](https://arxiv.org/abs/math/0603277) · [Kilani](https://zenodo.org/records/23058762) · [Volkenborn residue](../kilani-two-places/check_residue.py)

Six odd indices $m=1,3,5,7,9,15$ give agreement modulo $2^{300}$. For three kernels with odd pole indices, the Taylor calculation of the moments of $t^k A(t)/B(t)$ for $0\le k\le4$ agrees with substitution of $X_2=(128/127)\zeta_2(7)$ into the rational moment pairs at the same precision. The checker uses exact rational Taylor coefficients through order 190, bounds the remaining terms, and includes an independent real Hurwitz check. [Two-place checker](check_two_places.py)

## Single determinants and their products

For the kernels with numerator one and the first $h$ odd pole indices, $Q$ is the primitive integer determinant polynomial in the variable $X$ normalized for $\zeta(7)$. Set $H=\log\sum|Q_i|$ and $m_2=v_2(Q(X_2))\log 2-H$. Higher margins and lower real log absolute values give the respective favorable directions.

| $h$ | Real $\log\lvert Q(\zeta(7))\rvert$ | $H$ | $v_2(Q(X_2))$ | $m_2$ |
|---:|---:|---:|---:|---:|
| 8 | 166.62271743 | 389.96277606 | 191 | −257.57166457 |
| 16 | 857.79471983 | 1718.80130719 | 806 | −1160.12467966 |

For the square of the first row the degree is 16, the real log absolute value is $333.24543486$ and the 2-adic margin is $-515.14332915$. Its real log and valuation double. Its height obeys $H(Q^2)\le2H(Q)$ by coefficient convolution. Primitivity is preserved by Gauss’s lemma. A comparison that permits products must therefore include products of lower-degree controls. Moving beyond the line segment joining two single degree-$h$ controls does not by itself demonstrate an improvement over those products. The earlier 20 single-kernel comparisons and their numerical gaps retain their stated meaning. [Data for the original grid](../kilani-two-places/comparisons.csv) · [Square calculation](check_two_places.py)

The odd-only degree-sixteen family with zeros at the first $n$ odd indices and poles at the next sixteen has smallest measured real log $857.79471983$ at $n=0$ in the 25-case search ($0\le n\le4$, multiplicities $1,\ldots,6$ with duplicates omitted). Its gap to the single degree-sixteen Fauzan control is $685.06745990$. A further 24 controls use zeros at integer squares and odd half-integer shifts. The first 49 rows of the table contain both searches. The remaining 468 rows reproduce the earlier real scans at weights five and seven and degrees 16 and 20. The columns `n,b,offset_or_c` are the parameters used by the generator. H1 uses consecutive half-lattice indices, H3 uses $(t+1)^b$ with odd pole indices starting at 3, and H4 adds a half-integer zero to an integer-pole kernel. All gaps use the listed single-polynomial reference for their own weight and degree. The smallest H3 gap at weight five and degree sixteen is about $590.28$. The $800$-plus gap at degree sixteen belongs to weight seven. [517 parameter rows](real-controls.csv) · [Generator and reference constants](survey.py)

The substitution relating the two sets of nodes is $t=-y$, with $y=x^2$ on the Kilani side. At $y=(m/2)^2$ the simple-pole coefficient depends only on the test polynomial’s value. In the Kilani block, the order-three Laurent coefficient of a fourth-order pole also involves its first derivative. The rational term can involve derivatives through order three. Sharing the squared nodes therefore does not identify the moment functionals. In the block indexed by odd monomials the additional factor $y$ corresponds to $-t$. [Kilani parity blocks](../kilani-two-places/README.md)

## Verification and reproduction

Grade C finite controls and normalization correction. A separate Claude audit identified the product issue and the restriction to odd indices. The real shift formula received a separate paper check. For publication all 517 real rows were recomputed from rational partial fractions and exact determinant interpolation, checked at two working precisions and compared to the earlier values. The 2-adic calculation was repeated with a fresh Mahler sum, exact rational arithmetic and the saved higher-precision residue. The real logarithms are numerical. No ChatGPT review, Lean formalization or external peer review of these calculations is recorded. They yield no irrationality conclusion for real $\zeta(7)$.

From this directory with Python 3 and mpmath, run the two commands below. Compare the generated CSV with the published one. The default generator emits the first 49 controls.

~~~sh
python3 check_two_places.py
python3 survey.py --all > recomputed.csv
~~~

[Mixed determinants at two places](../mixed-hankel/README.md) gives the Volkenborn normalization proof, all 1,912 mixed polynomials by their defining parameters, and the finite definiteness correction. [Abel–Plana and the residue term](../abel-plana/README.md) compares the two parity blocks at odd sizes 3, 5 and 7.
