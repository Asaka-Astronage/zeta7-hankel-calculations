# The residue term in the real Kilani functional

For the tested odd sizes $n=3,5,7$, an Abel–Plana decomposition separates the real functional $-L_\pm$ into a decaying integral $\mathcal I$ and a residue term $\mathcal R$. The two parity-block determinants of the full functional are numerically close to those of $\mathcal R$. For the product of the two blocks, the difference $\log|\det\mathcal R|-\log|\det\mathcal I|$ divided by $n^2$ is about 34.0, 31.8 and 30.9 respectively. These are three finite measurements. The comparison concerns the real value of a determinant before primitive normalization.

## Decomposition and proof sketch

For odd $n$ put $x=t+n/2$, $x_k=n/2-k$ for $-n\le k\le2n$, and
$$W(x)=2x\frac{\prod_{a=-(n-1)/2}^{(n-1)/2}(x-a)^6}{\prod_{k=-n}^{2n}(x-x_k)^4}.$$
Let $P(x)=Q(x^2)$ with $\deg Q\le 3n$. Then $f=PW$ is odd. The real twin satisfies $-L_\pm(P)=\sum_{x=1}^{\infty} f^{(4)}(x)$, with the central integer nodes contributing zero. Set
$$\rho(y)=\frac{\prod_{a=1}^{(n-1)/2}(y^2+a^2)^6}{\prod_{x_k>0}(y^2+x_k^2)^4},\qquad k(y)=(e^{2\pi y}-1)^{-1}.$$
The candidate representation is $-L_\pm(P)=\mathcal I(Q)+\mathcal R(Q)$, with
$$\mathcal I(Q)=4\int_0^\infty Q(-y^2)y^7\rho(y)k^{(4)}(y)\,dy,$$
$$\mathcal R(Q)=\sum_{x_k>0}\left(16\pi^6[\epsilon^{-2}]f(x_k+\epsilon)+\tfrac{136}{3}\pi^8[\epsilon^{-4}]f(x_k+\epsilon)\right).$$

Integrating $f^{(4)}(z)\pi\cot(\pi z)$ and deforming to the imaginary axis gives the decaying kernel and the residues at the positive half-integer poles. Four integrations by parts move the derivatives to the kernel. The seventh-order zero of $f$ at zero removes boundary terms there. Near each half-integer the fourth derivative of $\pi\cot(\pi z)$ starts with $-16\pi^6\epsilon-(136/3)\pi^8\epsilon^3$. This yields the two principal-part coefficients above. Full contour estimates for the derivation have not been independently checked.

Since $k^{(4)}=(2\pi)^4\sum_{\ell\ge1}\ell^4 e^{-2\pi\ell y}$, the integral carries the same exponential factor that produces the $2\pi\sqrt{\tau}$ term in the Fauzan real-energy comparison after $y=n\sqrt{\tau}$. Its rational external field contributes $-6\int_0^{1/2}\log(\tau+u^2)\,du+4\int_0^{3/2}\log(\tau+u^2)\,du$. The residue involves rational multiples of $\pi^6$ and $\pi^8$. Kilani's obstacle-energy estimate controls coefficient height. The direct comparison here evaluates a real linear form, which retains those residue terms. [Fauzan, real integral](https://doi.org/10.5281/zenodo.22826419) · [Kilani, height estimate](https://zenodo.org/records/23058762)

## Finite determinant comparison

Set $K=3n+1$. Block A uses moments of $s^{i+j}$ and block B those of $s^{i+j+1}$ with $s=x^2$. Both have size $K/2$. The table gives natural logarithms of determinant magnitudes.

| $n$ | Block | $-L_\pm$ | $\mathcal R$ | $\mathcal I$ |
|---:|:---:|---:|---:|---:|
| 3 | A | 0.90745508 | 0.90745441 | −146.63 |
| 3 | B | 13.165808 | 13.165808 | −145.47 |
| 5 | A | −93.12361 | −93.12361 | −481.86 |
| 5 | B | −65.946835 | −65.946835 | −473.11 |
| 7 | A | −279.93803 | −279.93803 | −1024.80 |
| 7 | B | −235.55755 | −235.55755 | −1006.20 |

At $n=3$ the relative determinant discrepancies between the full and residue terms are $6.73\times10^{-7}$ and $3.46\times10^{-8}$. Direct quadrature checks every moment $s^j$, $0\le j<K$, against the sum of integral and residue. The largest normalized discrepancies are $3.88\times10^{-81}$, $2.33\times10^{-73}$ and $7.67\times10^{-70}$ for the three sizes. In particular $10^{-70}$ is too small as a common upper bound. Direct summation before integration by parts also checks $n=3,j=0,1$.

The integral alone is positive on squares in A and negative on shifted squares in B because $s=-y^2$ on the imaginary axis. Both full blocks of $-L_\pm$ are positive definite at the tested sizes. This sign distinction and the observed determinant gap describe a specific obstruction to importing an integral-only bound. A simple-pole, fifth-derivative model and a mixed pole-order model have been proposed to suppress the residues. Finite measurements for variable pole orders are now available. The asymptotic arithmetic and real margins remain open. [Certified signs for the full finite range](../mixed-hankel/README.md)

## Reproduction and review

~~~sh
python3 quadrature.py 3 5 7
python3 direct_sum.py
python3 residues.py
~~~

Python 3 and mpmath are required. The quadrature computes the integral directly and uses exact rational local coefficients for $\mathcal R$. The separate residue program re-expands the principal parts and takes the integral as the difference from the full functional at $n=3,5$. Those two checks share the real moment implementation. [Quadrature and Hankel blocks](quadrature.py) · [Direct-sum diagnostic](direct_sum.py) · [Separate residue expansion](residues.py)

Grade C working draft. A separate Claude calculation checked the residue and determinant table for $n=3,5$. All three sizes were rerun for release. The earlier ChatGPT review concerned the signs of the full forms and the mixed scan. This Abel–Plana argument has no recorded ChatGPT review, Lean formalization or external peer review. The finite values alone give no asymptotic estimate or result on real $\zeta(7)$.

[Variable pole orders](../variable-pole-orders/README.md) compares 161 profiles with degree-matched controls, resolves four 2-adic valuations and checks how the residue contribution changes when the contour moves.

[Davidson’s Pearson family restricted to ζ(7)](../pearson-windows/README.md) reports 335 single-value profiles, wider-window controls and a contour boundary term of rank at most the derivative order.
