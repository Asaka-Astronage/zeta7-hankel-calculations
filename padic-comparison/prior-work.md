# Which weight-seven result had already been claimed?

The suggestion that an individual irrationality claim for $\zeta_2(7)$ using Hankel determinants was missing from the literature is withdrawn. Ijtihed Kilani posted precisely such a claim in September 2026. Li Lai explicitly credits it in the introduction to the October 2026 revision of his paper. We verified the statement and the citation. The full determinant proof and its numerical enclosures have not been independently audited here. [Kilani, preprint v2](https://zenodo.org/records/23058762) · [Lai, introduction and reference 29](https://arxiv.org/html/2610.06838v2)

Kilani uses moments of a Volkenborn integral in the span of $1,\zeta_2(7)$. The preprint combines a 2-adic determinant valuation, a real logarithmic-energy estimate, and bounds on odd denominators. An auxiliary prime supplies nonvanishing. The reported margin in Table 1 is at least 1.885 bits on its normalized $n^2$ scale. The use of a real estimate inside that proof concerns coefficient size. Irrationality of the classical real $\zeta(7)$ would require a separate argument. [Kilani, §§1, 4, 6–9](https://zenodo.org/records/23058762)

| Source | What the source establishes or claims | Scope of this check |
|---|---|---|
| Lai's earlier four-value theorem | At least one of $\zeta_2(7),\zeta_2(9),\zeta_2(11),\zeta_2(13)$ is irrational. | Earlier group result, with a different conclusion from isolating weight seven. [Lai](https://arxiv.org/abs/2304.00816) |
| Devincenzis | Separate construction with a Lean 4 development for an individual weight-seven Volkenborn value. | The repository describes a formal statement for $J(6)/768$. The identification with the Kubota–Leopoldt value is cited analytically. We read the stated boundary and did not rebuild that development. [Author's statement and definitions](https://github.com/gmDevi/zeta2-7-lean) |
| Long | A preprint claims a larger family of individual $p$-adic results, including weight seven at $p=2$. | The manuscript requests specialist review. A separate, unrefereed assessment questions a large-prime estimate. We have not adjudicated that issue. [Assessment](https://github.com/gmDevi/zeta2-7-lean/blob/master/docs/long_review.md) [Author's repository](https://github.com/octonion/p-adic-zeta-irrationality) |
| Kilani's short-interval preprint | States a further construction whose specialization includes $\zeta_2(7)$. | Bibliographic cross-check only. [Preprint](https://doi.org/10.5281/zenodo.23284853) |

## What crosses between settings

For fixed $p$-adic evaluation points outside the unit disc, Bernoulli expansions that enter the Padé construction can converge. On the real side, the same rational approximant can be evaluated while the normalized error behaves differently. The [finite weight-five calculation](README.md) gives an explicit example. A lack of tensor-compatible period machinery in a function-field analogy does not establish a necessary obstruction to irrationality by rational approximants. Here the comparison reduces to estimates for the linear forms and denominators. [Beukers](https://arxiv.org/abs/math/0603277) · [Function-field comparison](../staircase-controls/function-field.md)

For $\zeta_q(s)=\sum_{k\ge1}q^k\sum_{d\mid k}d^{s-1}$ and $1/q$ an integer of absolute value greater than one, Krattenthaler–Rivoal–Zudilin obtained an odd-weight set through 11 containing an irrational value. Jouhet–Mosaki reduced its upper endpoint to 9. Neither disjunction singles out weight seven. Estimates on the $n^2$ scale at fixed $q$ supply no transferable irrationality bound here under the limit $q\to1$. [Krattenthaler–Rivoal–Zudilin](https://arxiv.org/abs/math/0311033) · [Jouhet–Mosaki](https://arxiv.org/abs/0712.1762)

[Kilani’s Hankel polynomials at the real and 2-adic places](../kilani-two-places/README.md). The finite comparison supplies the parity factorization, all 20 same-degree controls and independent evaluations at selected points.
