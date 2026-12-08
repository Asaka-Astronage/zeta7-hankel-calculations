# Variable pole orders in the two-place Hankel construction

All 161 tested pole profiles gave a larger $\log|Q(\zeta(7))|$ than the recorded Fauzan control of the **same polynomial degree**. For the 140 band profiles the smallest excess was **604.39 nats for the full determinant and 316.23 for a parity factor**. Ten factors improved the 2-adic margin beyond the tested product frontier. Their real values remained large. These are finite comparisons through degree 40. They give no irrationality conclusion for $\zeta(7)$.

| Profiles | Distinct profiles | Parity-factor occurrences | Smallest full excess | Smallest factor excess |
|---|---:|---:|---:|---:|
| Inner quartic band, outer simple poles or all-quartic endpoint | 140 | 280 | 604.390058 | 316.230213 |
| Mixtures of pole orders 1 through 4 | 21 | 42 | 1621.277277 | 858.418102 |

Each excess is the logarithm of the absolute real value minus the corresponding degree-matched control logarithm. A distinct profile is an $(n,K,r)$ tuple. An occurrence counts one parity factor within one profile. The band minimum for a factor is the even block at $n=5,K=8,\rho=5/4$ in the minimum-radius configuration.

## Kernel, rank and comparison

For odd $n$, even $z$ and $r_i\in\{0,1,2,3,4\}$ at $x_i=i+1/2$, reflect the positive nodes about zero and use
$$W(x)=\frac{2x\prod_{a=-(n-1)/2}^{(n-1)/2}(x-a)^z}{\prod_{i\ge0}(x^2-x_i^2)^{r_i}}.$$
All recorded profiles use $z=6$. The total pole multiplicity $P_{\rm tot}=2\sum r_i$ must be at least $2K+zn+1$. This ensures $x^{2K-2}W(x)$ decays at least quadratically. In the scan, $n=5,7,9,11,13$ for band profiles and $n=5,7,9$ for mixed profiles. The band places quartic poles at $|x|<\rho n$ and completes the required multiplicity with simple poles. The recorded inputs also include fixed-total and all-quartic controls. Every exact order vector is in the [profile table](profiles.json.gz).

Write the even moments of the real functional as $u_j+Xv_j$ at $X=\zeta(7)$. Their sign convention is $-L_{\pm}(P)=\sum_{x\ge1}(PW)^{(4)}(x)$ for even test polynomials on the tabulated kernels. Reflection splits the determinant into Hankel blocks of sizes $\lceil K/2\rceil$ and $\lfloor K/2\rfloor$ with shifts 0 and 1. Let $Q_A,Q_B$ be their primitive integer polynomials, up to sign, and $Q=Q_A Q_B$. For the 2-adic functional use $X_2=(128/127)\zeta_2(7)$. With $H=\log\|Q\|_1$, the two margins are $m_\infty=-\log|Q(\zeta(7))|$ and $m_2=v_2(Q(X_2))\log2-H$. Larger margins are better.

Let $N_r$ count nodes of order $r$ on **both** sides. The coefficient of $X$ only sees the order-three Laurent term of $PW$. At a quartic pole it depends on the value and first derivative of $P$; at a cubic pole it depends on the value. Applied to $P=fg$ this gives a bilinear form of rank at most two and one per node respectively. Thus $\deg_X\det(U+XV)\le\operatorname{rank} V\le\min(K,2N_4+N_3)$. Equality in both inequalities holds on all the tabulated profiles. The contour residue matrix uses at most $r_i-1$ jets at each positive node of order $r_i\ge2$, which also bounds the rank of each parity block after summing over nodes. The replay obtains the generic rank of $R_6+tR_8$ using rational specializations up to the block size plus one. A minor of size $s$ has degree at most $s$, and $\pi^2$ is transcendental.

The recorded Fauzan references minimize the real logarithm over a finite parameter grid. Up to degree 20 the grid has $0\le N\le3$, $2\le\beta\le9$. At degrees 21 through 27 it has $0\le N\le2$, $3\le\beta\le8$. At larger degrees it uses $(1,5),(1,6),(1,7),(0,6),(2,6)$. For smaller reference values the reported excess would increase. [37 reference degrees](fauzan-controls.json) · [All-quartic controls](kilani-controls.json.gz)

## Which products were compared

At fixed total degree the calculation forms a Pareto frontier by **adding** the two margins of Kilani, Prévost-type and Fauzan generators. The real margin is additive. The 2-adic margin of a product can exceed the sum because its coefficient norm can be smaller than the product of the norms.

For 312 factor occurrences a reconstructed comparison product dominates in both coordinates. The other ten occur in the minimum-radius $\rho=5/4$ family at $(n,K)=(5,8),(7,12),(7,16),(9,16),(11,24)$, two parity factors per point. At these ten points, the replay measured all 306 candidate comparisons retained on the additive frontier with sufficient real margin. None of those products dominated. Pruning by additive margins can discard a product whose coefficient norm later shrinks. The ten exceptions are relative to the tested products. [Generator margins](frontier-generators.json.gz) · [Closest margins for the ten exceptions](product-comparisons.json) · [Reconstruct the products](products.py)

## Four exact valuations at the precision limit

The earlier full-polynomial calculation reached a common lower bound of 13,964 bits in four rows with $n=13,K=40$. Both parity factors in each row have valuations below the working precision. Evaluating them separately and adding their valuations gives the full value.

| Band radius $\rho$ | $v_2(Q(X_2))$ | $m_2$ in nats |
|---|---:|---:|
| $3/4$ | 17,355 | −5,836.79 |
| $1$ | 17,343 | −2,753.21 |
| $5/4$ | 17,283 | −397.41 |
| $3/2$ | 17,307 | +1,098.48 |

At the all-quartic endpoint this resolves even the sign of the margin. The table retains the old lower bound in the four affected records. Grouping all 161 profiles by $(n,K,z,P_{\rm tot})$ gives 28 classes. Within every class the measured valuation of the nonprimitive determinant, $v_2(\Delta)=v_2(\operatorname{content})+v_2(Q)$, is constant. At $n=13,K=40,P_{\rm tot}=160$ it is 10,083 for all six radii. This is a finite observation.

The arithmetic tradeoff is visible already at $n=11,K=34$. Shrinking the quartic band from the Kilani endpoint to $\rho=1/4$ lowers the even residue rank from 17 to 9. The difference $\log|\det(-L)_A|-\log|\det\mathcal I_A|$ falls from 1802.04 to 29.54. The full height rises from 7777.47 to 11477.18, while the full $m_2$ falls from +753.78 to −7718.94. Across the 161 profiles, $H-\log|Q(\zeta(7))|$ never exceeds 24.47 nats.

## Moving the contour and cancelling a residue

At a half-integer node with local parameter $e$, $c=\pi\cot(\pi x)=-\pi\tan(\pi e)$. Its fourth derivative is $-16\pi^6 e-(136/3)\pi^8 e^3+O(e^5)$. If $f=PW$ has order at most four there, the residue of $fc^{(4)}$ is $-16\pi^6 a_{-2}-(136/3)\pi^8 a_{-4}$. For general coefficients the terms may cancel, for example $a_{-4}=1$ and $a_{-2}=-(17/6)\pi^2$. For rational coefficients local vanishing forces both coefficients to vanish. Vanishing after summation only requires the two rational **sums** to vanish. [Symbolic check](local_residue.py)

For a pole-free vertical line $\Re x=c$ to the left of the first nonzero summand, the cotangent contour gives $-L_{\pm}=\mathcal R_c+J_c$. The residue sum uses nodes strictly to the right of the line, with the sign opposite to the local residue above. The vertical integral is $J_c=-\tfrac12\int_{-\infty}^{\infty}(PW)^{(4)}(c+iy)\cot(\pi(c+iy))\,dy$. At $n=5,K=16$ with two positive quartic and 24 positive simple poles, moving from $c=1/4$ to $9/4$ crosses both quartic nodes. For $P=1$, $J_c/(-L_{\pm})$ goes from about 0.0275 to 1. Simple poles contribute zero and $\mathcal R_{9/4}=0$. The determinant has the same value on either contour. Thus a large residue contribution on the original contour is a feature of that representation. [Earlier contour calculation](../abel-plana/README.md) · [Shifted-contour quadrature](shift_contour.py)

There is also a restricted inner-band obstruction. The band $|x|<n/2$ contains $n-1$ half-integer nodes. For derivative order $m=4,5,6$, imposing $z\ge m+1$ at the integer summands and imposing the termwise weight window $r\le8-m$ would require $(8-m)(n-1)\ge 2K+(m+1)n+1$. This is impossible for $K,n\ge1$. The count leaves open cancellations among distinct higher-weight terms.

## Verification and reproduction

Grade C computational research note. A separate Claude/Opus audit identified the degree loss before the scan, checked ten small moment profiles and reviewed the restricted pole count. A separate implementation evaluated the $n=5,K=16$ real moments as a direct sum at 80 decimal digits. Its block logarithms are −768.878479642 and −754.717414165. The independent Mahler-sum calculation at the same band profile gives $v_2(\Delta)=1460$, $v_2(\operatorname{content})=-42$ and $v_2(Q)=1502$. The all-quartic control gives the same first valuation and primitive valuation 2452. The contour quadratures are numerical. No ChatGPT research review or Lean formalization covers this variable-order scan.

All 50 all-quartic control rows and all 816 parameter choices on the recorded Fauzan grids were also recomputed. The release replay reconstructs rational moment pencils, their primitive determinants and both parity factors for all 161 profiles. FLINT certifies the irreducibility of the 322 factor occurrences by intersecting possible factor degrees modulo primes. Arb bounds the real logarithms. A Volkenborn integral supplies $4\zeta_2(7)$ modulo $2^{17200}$. Residue/integral block logarithms use precision-doubled mpmath and carry a convergence flag. Run from this directory with Python 3.10+, python-flint, SymPy and mpmath.

```sh
python replay.py
python products.py
python controls.py --grid
python moment_crosscheck.py
python direct_real.py
python local_residue.py
python shift_contour.py
python direct_padic.py 5 16 3000 1700 4,4,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1
```

For one profile, pass a JSON object to [the evaluator](evaluate.py) on standard input, for example `{"n":5,"K":16,"z":6,"rpos":[4,4,4,4,4,4,4,4]}`. Set `IR` to false to skip the contour determinants or `stage` to 1 for real measurements only. Non-decaying inputs return the pole-order deficit. The field `logcontent` refers to the full rational determinant before primitive normalization. The optional valuation breakdown evaluates a Kilani-style comparison expression at the supplied total order. Its general validity for arbitrary variable-order inputs is unproved here.

Kilani supplies the 2-adic starting construction. The real comparisons use Fauzan's Hankel family and Prévost-type controls. Reflection and parity cancellation in zeta linear forms have a long history; the finite profile and contour comparisons here concern this particular family. [Kilani](https://zenodo.org/records/23058762) · [Fauzan](https://doi.org/10.5281/zenodo.22826419) · [Fischler's survey](https://numdam.org/item/SB_2002-2003__45__27_0/) · [Earlier two-place normalization](../kilani-two-places/README.md)

[Varying the numerator zero order](zero-orders/README.md) lowers the best observed normalized gap to 11.4667, recovers 67 random inputs and distinguishes irreducible parity factors from their product.
