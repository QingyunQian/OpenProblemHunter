# Endpoint reverse entropy and purity suffice for dense local Gibbs testing

[PC-90429](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90429) · [Prior result #3971](https://github.com/OpenRSI-Foundation/physics-commons/issues/3971) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/f70ab7247b73e934aee19254c711d437afb6f807/problems/PC-090429-dense-gibbs-testing)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The single-copy O(n^(k/2)/epsilon^2) upper bound of #3971 extends to any temperature under two dimension-free endpoint promises. No bounds on inverse moments, intermediate purity or the spectral width of the exponent are required. This does not give a uniform low-temperature theorem over the original class.

## Argument

Let $\tau$ be normalized trace, $f=2^n\rho$, $g=2^n\sigma$ for two Gibbs sources with degree at most $k$ in the Pauli basis. Fix constants $K\ge0$, $R\ge1$. For each endpoint $h=f,g$ assume
$$-\tau\log h\le K,\qquad \tau h^2\le R.$$
The former is relative entropy from the maximally mixed state. These conditions include the high-temperature regime of #3971, since bounded direct and inverse second moments imply both by Jensen. They also include $\rho\propto\exp(\sum_i Z_i/\sqrt n)$ at inverse temperature one, since $\log\cosh x\le x^2/2$ gives $K=1/2,R=e^2$.

### Curvature from a small bad subspace

Write $h_s=\exp(D_s)/\tau\exp(D_s)$ along the line between the traceless log densities. By convexity of log partition, $-\tau\log h_s\le K$ throughout. Since $\tau(\log h_s)_+\le\tau h_s=1$, the projector $Q$ onto eigenvalues below $\alpha=\exp[-16\cdot9^k(K+1)]$ satisfies $\tau Q\le1/(16\cdot9^k)$. For any traceless degree-at-most-$k$ Hermitian $B$ put $C=B-\tau(h_s B)I$. Use normalized Schatten norms. The degree-fourth-moment estimate of [Montanaro and Osborne](https://arxiv.org/abs/0810.2435) gives
$$\tau QC^2\le\sqrt{\tau Q}\,\|C\|_4^2\le 3^k\sqrt{\tau Q}\,\|C\|_2^2\le\|C\|_2^2/4.$$
Deleting all entries touching $Q$ leaves at least half the squared norm. Differentiation of the matrix exponential gives the log partition Hessian as $\int_0^1\tau(h_s^u C h_s^{1-u}C)\,du$. In an eigenbasis every retained entry has weight at least $\alpha$. Thus curvature is at least $c\|B\|_2^2$, $c=\alpha/2$, since centering by a scalar only increases the tracial squared norm of traceless $B$.

For the difference of exponents let $b$ be the Pauli coefficient vector and $\Delta$ the corresponding difference in the vector of all weight-one through weight-$k$ expectations. Integrating gives $b\cdot\Delta\ge c\|b\|^2$. The same dot product is symmetrized relative entropy, at least $\|\rho-\sigma\|_1^2$ by Pinsker. Hence under separation $\varepsilon$, $\|\Delta\|^2\ge c\varepsilon^2$.

### Measurements

Measure one independent uniform Pauli axis per site, outputting $3^{|P|}$ times the product of outcomes for each matched string $P$ and zero otherwise. The vector $Y$ is unbiased. For a unit coefficient vector $v$, its linear statistic under the mixed state has second moment at most $3^k$ and fourth moment bounded by a constant depending only on $k$, by the six-point product argument in #3971. The measurement likelihood ratio for $h$ has second moment at most $\tau h^2$ by diagonal pinching at each choice of axes. Cauchy–Schwarz now gives endpoint covariance operator norm $O_{k,R}(1)$. With $m$ copies per source in each of two independent batches, dot the sample mean differences. Its expectation is $\|\Delta\|^2$ and variance at most $C_{k,R}(M/m^2+\|\Delta\|^2/m)$ by independence, where $M=\sum_{j=1}^k3^j\binom nj$. Thresholding at $c\varepsilon^2/2$ and taking $m=C_{k,R,K}\sqrt M/\varepsilon^2$ gives error at most one third by Chebyshev. Constants may be very large. The promises apply under both hypotheses.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
