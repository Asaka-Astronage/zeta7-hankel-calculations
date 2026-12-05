# Generalized Hankel kernel controls for ζ(5) and ζ(7)

This Grade C methods note contains seven exact finite factorization checks, block-degeneracy controls and nine evaluations testing the rounding of a kernel parameter. The methods underwent an internal audit. A separate check reproduced degeneracy and identified a numerical precision diagnostic that needed correction. The seven primitive polynomials were also compared coefficient by coefficient to the earlier single-block implementation at publication. There is no completed ChatGPT mathematical review, Lean formalization, interval certificate for the logarithms or external referee report for this note.

## Determinant and finite controls

For the Fauzan family let $D_K(t)=\prod_{j=1}^K(t+j^2)$ and $W=D_N^\beta/D_K$. More generally choose blocks $(W_r,h_r)$ with polynomial numerator and simple denominator poles at negative integer squares. With $h=\sum_r h_r$ and $0\le i<h$, the column $(r,k)$ for $0\le k<h_r$ has entries $\mu_X(W_r t^{i+k})$. The moment functional is affine in $X$ and specializes at $X=\zeta(s)$. The code uses exact Bernoulli polynomial moments and partial fractions, clears each column's denominators, evaluates integer determinants by Bareiss elimination and interpolates at $h+1$ integer values. Dividing the resulting rational polynomial by its positive rational content gives the primitive integer polynomial $P$. [Implementation](oracle.py) · [Earlier one-block implementation](../code/hankel_beta.py) · [Fauzan's construction](https://doi.org/10.5281/zenodo.22826419) · [Romik's audit](https://github.com/danromik/zeta5-irrationality)

- If $W_2/W_1=A/B$ in lowest terms, $\deg A<h_1$ and $\deg B<h_2$, then $AW_1-BW_2=0$ gives an exact column dependence. With $W_1=D_2^6/D_{16}$, both ratios $1/(t+17^2)$ and $t/(t+17^2)$ give the zero polynomial at block sizes $(7,7)$. For ratio $1/(t+4)^6$, the second block of size 6 gives degree 14 with first block size 8. Sizes $(7,7)$ and $(6,8)$ give zero. The criterion is sufficient. A general block determinant has no automatic positive Gram representation. [Block controls](block_controls.py)
- At $(K,N)=(12,1),(16,2),(20,2)$ the polynomials for $(s,\beta)=(7,8),(5,6)$ are irreducible over $\mathbb Q$ with degrees 11, 14 and 18 respectively. At $(7,24,2,6)$ in $(s,K,N,\beta)$ order the degree is 22, again irreducible. The factor command also checks every rational coefficient against the single-block implementation. Exact factorization is useful because a nonconstant factor can have a smaller absolute value at $\zeta(s)$ than the whole product. These seven cases do not decide other kernels. [Exact factor checks](finite_controls.py) · [Output](results.txt)
- For a primitive integral polynomial of degree $h$, any common fixed divisor of $b^h P(a/b)$ on coprime integer pairs divides $h!$. Indeed restrict to $b=1$. All forward differences of $P$ at zero are divisible by the fixed divisor. Expanding in binomial polynomials shows that it divides every coefficient of $h!P$, whose content is $h!$. This distinguishes coefficient content from fixed divisors of values. The argument gives a ceiling on that particular source of divisibility.
- The single-block $X$-coefficient matrix is a sum of at most one rank-one matrix per pole, so the determinant degree is bounded by the smaller of $h$ and the number of poles. The control with four poles and $h=8$ has degree four. The two positive single-kernel controls both evaluate with positive sign. Decimal stability is tested at increasing precisions, requiring consistent sign and logarithm at two successive precisions. The zero polynomial is detected by exact coefficient arithmetic.

## Sensitivity to the numerator cutoff

At $s=7,\beta=6$, take $K=20,24,28,32,36$ and $N=\lfloor K/10\rfloor$ or $\lceil K/10\rceil$. The five linearly interpolated values of $\log|P(\zeta(7))|/K^2$ at $N=K/10$ are $0.6721,0.7036,0.7581,0.7894,0.7594$. The interpolation summarizes the two integer calculations and has no determinant interpretation at noninteger $N$. On this grid, fitting $aK^2+cK$ to the interpolated logarithms gives $a=0.8793$. Including $K\log K$, $K$ and a constant gives $a=-9.218$ with condition number about $5.1\times10^5$ in the stated unscaled basis. The leading fitted coefficient is sensitive to the model. These measurements support no asymptotic sign or irrationality conclusion. [Fit calculation](fit_sensitivity.py) · [Full numerical output](results.txt)

Run these commands in this directory with Python 3, mpmath, NumPy and SymPy. The block tests include an exact zero-polynomial outcome and report real-valued logarithms only for nonzero polynomials.

~~~sh
python3 block_controls.py
python3 finite_controls.py factor
python3 finite_controls.py rounding
python3 fit_sensitivity.py
python3 oracle.py 7 20 2 8
~~~

[Finite kernel survey, determinant identities, signed-numerator counts and independent G46 controls](../finite-kernel-survey/README.md) — exact polynomial calculations, numerical evaluations and corrected comparisons by degree.
