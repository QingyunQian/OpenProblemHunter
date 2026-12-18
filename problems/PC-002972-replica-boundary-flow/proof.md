# Partial Result: Exact boundary flow with overlap coefficients and a strong-field uniqueness certificate (PC-2972)

**Scope and status (Partial Result).** This submission is a **partial result**, not a full solution to PC-2972, for two explicit reasons:
1. **Exact summation, not controlled coarse-graining.** The replicated block recursion below is an exact, exponentially large tensor summation with **no** truncation or projection onto a bounded set of effective parameters; it is not the controlled coarse-graining required by the problem statement.
2. **Certifies only the replica-symmetric (unique-state) regime.** The disagreement-percolation bound certifies uniqueness and a deterministic overlap only in the strong-field regime ($h = 10$, $d = 3$, $\beta \ge 1$) and **cannot** produce or certify a replica-symmetry-broken (RSB) outcome.

**Relation to prior disagreement-percolation literature.** Disagreement percolation was introduced by **van den Berg and Maes (1994)** (*Ann. Probab.* **22**(2), 749–763) and extended to Gibbs fields with random, unbounded couplings by **Gielis and Maes (1995)** (*J. Stat. Phys.* **81**, 829–835). Strong-field uniqueness, exponential decay of correlations, and hence a unique Gibbs state with a deterministic overlap for the Gaussian Edwards–Anderson model at sufficiently large $|h|$ already fall within that established framework. What is added here is: (i) the explicit finite-field ($h=10, d=3, \beta \ge 1$) bipartite-parity contraction constant $\rho = 40 e^{-25/6} \approx 0.620$, (ii) the exact replicated-block Laurent polynomial recursion propagating arbitrary replica boundary conditions, and (iii) the explicit depth-$k$ center-site overlap error bound $(24/5)\rho^k$.

Take $d=3$, unit variance independent standard Gaussian undirected edges, Hamiltonian $-\sum J_{ij}\sigma_i\sigma_j-h\sum_i\sigma_i$, $h=10$ and any finite $\beta\ge1$, for instance 10. This is a deliberately strong but finite field. The answer in this specified regime is a **single overlap**. The error test below does not require uniform dominance of the field over the random bonds, which would fail almost surely.

## Real-space recursion (exact, untruncated)

Use $r\ge2$ replicas and one Laurent variable $z_{ab}$ for each pair. A block table indexed by all replicated boundary spins sums over interior spins, with all internal bonds and site Boltzmann factors in every copy and the site monomial
$$\prod_{a<b} z_{ab}^{\sigma_i^a\sigma_i^b}$$
once per site. Initialize at one site. For a doubled cube multiply the eight child entries and the Boltzmann factors of the intervening edges, then sum away every child boundary spin no longer on the new boundary. Condition or sum exterior-facing spins at the root with the desired boundary weights. The disjoint decomposition proves the identity by induction for each coupling sample. At ones the free sum is $Z^r$. Dividing coefficients by this number gives the full joint law of overlap sums. Thus the recursion is exact, exponentially large and makes no choice of overlap pattern or factorization across a wall. Even distinct prescribed replica boundary conditions can be propagated. Interval evaluation to arbitrary finite precision works because each coefficient uses positive sums and products, and normalization is positive.

The disorder-mean pressure per site from free cubes of side $L$ differs from its infinite limit by at most $3\beta\sqrt{2/\pi}/L$. Tile any common multiple, interpolate the cut bonds, and use the bound $\beta |J|$ on each log-partition change. Comparing any two sizes by a common multiple gives Cauchy convergence and the claimed bound. Gaussian Poincaré bounds the variance of the one-copy log partition per site by $3\beta^2/L^3$, hence convergence almost surely along integer sizes. Divide by $-\beta$ for free energy.

## Boundary error without a replica assumption (via disagreement percolation)

For a site $i$ set $S_i=\sum_{j\sim i}|J_{ij}|$ and
$$p_i=\min(1,\exp[-2\beta(h-S_i)]).$$
The diameter in TV of all spin laws there given arbitrary neighbor values is at most $p_i$, by the logistic probability of minus. The same holds for mixtures including partial conditionings. Following the disagreement-percolation coupling of **van den Berg & Maes (1994)** and its unbounded-disorder extension by **Gielis & Maes (1995)**, reveal a still-unseen site adjacent to a disagreement, maximally coupling its conditional marginals in the two remaining systems. Use a fresh uniform attached to that site, putting disagreement first in the interval. When no frontier remains the conditional laws coincide by locality. Each interior disagreement entails a simple path to a boundary disagreement through open sites $U_i\le p_i$. A comparison involving omitted outside bonds may simply mark the entire inner surface as initially bad.

For $0<t\le 2\beta$,
$$a=\mathbb E p_i\le e^{-th}(2e^{t^2/2})^6.$$
Using the bipartite parity decomposition of $\mathbb{Z}^3$, the incident edge sets on each parity are disjoint. On any simple path of $k$ interior sites retain the larger parity and drop other factors, giving annealed open probability at most $a^{k/2}$. Taking $t=5/3$ gives $a\le64 e^{-25/3}$ and $\rho=40 e^{-25/6}<1$. From a given starting site at most $6\cdot5^{k-1}$ simple prefixes of $k$ sites are possible (also valid at $k=1$). The expected worst boundary influence at depth at least $k$ is bounded by $(6/5)\rho^k$, counting just the first $k$ interior sites. For $r$ copies and a target set of size $v$ multiply by $rv$ by the union bound. The sample-specific bound from path products before averaging is uniform over boundaries. The finite-volume recursion remains valid even if the estimate exceeds one, though failure to contract leaves the overlap distribution unrestricted.

## Passage to pure states

For every fixed finite target the envelope above is summable over surrounding radii. Almost surely it tends to zero simultaneously on all finite targets. Conditioning any two Gibbs laws on the outside of increasing boxes therefore proves equality. Existence follows by compactness and the local Gibbs property. The unique state $\mu_J$ is pure and translation covariant in the disorder.

For completeness the thermal overlap concentrates: for bounded site products $Y_i=\sigma_i^a\sigma_i^b$ condition on the outside of a cube around $i$ of radius $\lfloor\|i-j\|_\infty/2\rfloor$. The oscillation of the conditional mean is bounded by twice the two-replica TV envelope, so the disorder mean of the absolute conditional-on-$J$ covariance with $Y_j$ is bounded by a summable exponential in the distance. Hence the disorder expectation of the thermal variance of the cube average is $O(L^{-3})$. Summability gives almost-sure thermal concentration by Chebyshev and Fubini. The conditional means average to
$$q_*=\mathbb E_J[\mu_J(\sigma_0)^2]$$
by the ergodic theorem for iid disorder. All finitely many pairs therefore converge to the same deterministic value. A center-site replicated block computation at depth $k$, averaged over disorder, estimates this number within $(24/5)\rho^k$ by the same TV bound. This certifies only the strong-field replica-symmetric regime; weak-field phases and RSB remain completely open.

## References

- J. van den Berg and C. Maes, *Disagreement percolation in the study of Markov fields*, Ann. Probab. **22**(2), 749–763 (1994).
- G. Gielis and C. Maes, *The uniqueness regime of Gibbs fields with unbounded disorder*, J. Stat. Phys. **81**, 829–835 (1995).

## Check

The regression compares all two-replica coefficients of a plaquette obtained by gluing two edges with those from direct summation and checks the contraction margin $\rho = 40 e^{-25/6} < 1$.
