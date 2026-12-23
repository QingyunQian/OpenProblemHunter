# An area bound on modular variance and an exponential-overlap criterion for the von Neumann area law

[PC-7527](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7527)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For a unique gapped ground state the surprisal of a Schmidt value sampled with its probability has variance O(boundary) and explicit centered exponential moments on the inverse square-root boundary scale. Consequently the area law is equivalent to the existence of a rank exp(O(boundary)) approximation with squared overlap as small as exp(−O(√boundary)). We do not prove this overlap unconditionally.

## Argument

We use natural logs and the geometry of PC-7527. The argument applies in any fixed dimension. Compare [the entanglement spread bound](https://arxiv.org/abs/2004.15009) for smoothed entropies and [the obstruction for fixed Rényi order below one](https://arxiv.org/abs/2610.15199). Here the observable is centered at the unsmoothed von Neumann entropy, with no logarithmic losses in the fluctuation estimate. The exponential-moment interval shrinks with boundary size.

### Gap estimate for a tilted Schmidt observable

Write the ground vector as $\sum_i\sqrt{p_i}|i\rangle|i'\rangle$ over positive probabilities. Put $K_i=-\log p_i$, with random index of law p. Let $\Delta>0$ be the gap. Expand each crossing interaction into products $c A\otimes B$ with factors of norm at most one using local matrix units. Let J be the sum of absolute coefficients. Then $J\le C|\partial A_{\rm region}|$ since support sizes are bounded, every crossing term lies within a fixed distance of a cut edge in the box, and the incident norms are bounded.

For real f let F be diagonal with entries $f(K_i)$ on the first Schmidt basis, extended by zero elsewhere on that side. The gap implies
$$
 \Delta\,{\rm Var}_p f\le
 \langle F(H-E_0)F\rangle
 =\tfrac12\langle [F,[H,F]]\rangle.
$$
Terms wholly outside commute with F. Terms wholly inside have zero double-commutator expectation because F commutes with the reduced state. Each crossing product contributes in absolute value at most
$$
 \frac{|c|}{2}\sum_{ij}\sqrt{p_i p_j}\,|A_{ij}B_{i'j'}|\,|f(K_i)-f(K_j)|^2 .
$$
The absolute product matrix has row and column sums at most one by Cauchy–Schwarz, even after compression.

Use $f(x)=e^{tx/2}$ for $|t|\le1/4$. For probabilities $p\ge q>0$ put $u=\log(p/q)$. The mean-value inequality gives
$$
 \sqrt{pq}|p^{-t/2}-q^{-t/2}|^2
 \le p^{1-t}\frac{t^2}4 u^2 e^{-u/4}
 \le 3t^2(p^{1-t}+q^{1-t}).
$$
Indeed the maximum of $u^2e^{-u/4}/4$ is $16/e^2<3$. Summation yields, for $M(t)={\mathbb E}e^{t(K-{\mathbb E}K)}$,
$$
 (1-3Jt^2/\Delta)M(t)\le M(t/2)^2 .
$$
This controls both signs and uses the actual spectral gap, with no frustration-free assumption. Expansion at zero gives ${\rm Var}K\le12J/\Delta$.

### Absolute concentration and overlap

Put $B=1+J/\Delta$ and $t_0=1/(4\sqrt B)$. For $|t|\le t_0$ take logarithms and iterate. The correction at step j is at most $2^j\,6(J/\Delta)t^2/4^j$ using $-\log(1-z)\le2z$. The terminal term tends to zero by centering at fixed volume. Hence
$$
 \log M(t)\le12(J/\Delta)t^2,\qquad
 \Pr(\pm(K-S)\ge u)\le\exp(3/4-u/(4\sqrt B)),
 \quad S={\mathbb E}K .
$$
In particular every Rényi entropy at order $1-t$ in this window differs from S by at most $12(J/\Delta)|t|$. There is no conclusion at a fixed positive distance below one in growing volumes.

If a normalized vector of Schmidt rank at most R has squared overlap at least w, then the top R probabilities sum to at least w by projecting onto its first-side support. Their part with $K>\log(2R/w)$ has mass at most $w/2$. The lower tail just proved gives
$$
 S\le \log(2R/w)+4\sqrt B\,[3/4+\log(2/w)] .
$$
Writing b for the number of boundary bonds, this proves sufficiency of $\log R=O(b)$ and $-\log w=O(\sqrt b)$ for any nonempty cut. Necessity is immediate from Markov on the nonnegative K: the terms with $K\le2S$ carry at least half the mass and there are at most $\exp(2S)$ of them. Their normalized restriction supplies the witness. A trivial cut has zero entropy. Thus a counterexample sequence with $S/b\to\infty$ would have to lose even this exponentially small overlap for every fixed area exponent. The missing step is a general construction of such witnesses or a violating family.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
