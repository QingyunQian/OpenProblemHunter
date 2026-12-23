# Nearest-level selection equals a gap-weighted energy average at critical bandwidth

[PC-14873](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14873)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For critical bandwidth the independent shift has standard deviation σ of order N^(−3/4). The shifted-out matrix K gives an exact Gaussian-weighted Voronoi identity. Clipped box averages for the original H have total variation error at most φ(1)(w/σ)²/3 at half-width w, with φ the standard normal density. At width comparable to σ it is the two incommensurate box averages for H at all rational scaled offsets that characterize locally uniform convergence. The proposed limiting intensity law is still open.

[Patrick Lopatto, Supersymmetric Analysis of a Random Band Matrix at Criticality, Volume II](https://hexagonmath.org/pdf/2611.00367v2), Lemmas 7.1 and 7.4, already gives positivity of the Neumann profile, the diagonal lower bound, and in the complex Hermitian case the inverse-variance shift, its independence, the bound σ⁻² ≤ N√(1+4W²) and the Gaussian translation estimate (7.10)–(7.11). We use that argument as input and include a derivation for notation. The additions here are the factor two in the real diagonal variances, a matching upper estimate on the diagonal profile, clipped-cell transfer with explicit error and the two-width uniqueness test.

## Argument

### The independent displacement

Write $a_j=J_{jj}$ in the complex case and $a_j=2J_{jj}$ in the real case, so these are the variances of the diagonal entries. Put
$$
 \sigma^2=(\sum_j a_j^{-1})^{-1},\qquad
 Z=\sigma^2\sum_j H_{jj}/a_j,\qquad K=H-ZI .
$$
Then Z is normal with variance $\sigma^2$ and independent of K. Indeed its covariance with every diagonal is $\sigma^2$ and it is independent of off-diagonal entries. This is an inverse-variance weighting. The unweighted trace generally leaves correlations at the ends.

For $W=c\sqrt N$ one has $J_{jj}\asymp W^{-1}$ uniformly, including the ends. To verify this, the normalized Neumann modes are the constant and $\sqrt{2/N}\cos(\pi k(j-1/2)/N)$ for $1\le k<N$, with negative Laplacian eigenvalues $4\sin^2(\pi k/(2N))$, by substitution. Summing their squared entries with resolvent weights bounded by $(1+4W^2 k^2/N^2)^{-1}$ gives the upper estimate by integration. For the lower bound use the variational ratio $u_j^2/(\|u\|^2+W^2\sum|u_{i+1}-u_i|^2)$ with a tent of height one at j decreasing to zero over $\lceil W\rceil$ sites on either side, clipped to the chain. Its denominator is $O(W)$ uniformly. Hence $\sigma\asymp(NW)^{-1/2}\asymp N^{-3/4}$.

### Selection and de-averaging

For a matrix A let $m_j$ denote $N|u_j(i(N))|^2$ in increasing eigenvalue order and let $C_j(A)$ be the interval between the two adjacent spectral midpoints, extended to infinity at the ends. The spectrum is simple almost surely by absolute continuity of H and invariance of multiplicities under scalar shifts. For any Borel mark set D write $P_E(D)$ for the probability the nearest eigenvalue's mark lies in D. With $\phi_\sigma$ the centered Gaussian density,
$$
 P_E(D)=\mathbb E_K\sum_j 1_{m_j\in D}\int_{C_j(K)}\phi_\sigma(E-y)\,dy .
$$
This identity keeps the entire neighboring gap information. Conditional on K the nearest mark is a measurable function of $E-Z$. By data processing,
$$
 \|P_E-P_{E+u}\|_{\rm TV}
 \le 2\Phi(|u|/(2\sigma))-1\le |u|/(\sqrt{2\pi}\sigma)
$$
for standard normal CDF $\Phi$. This estimate is uniform in the energy, observation site and even in the choice of a vector of phase-invariant eigenvector marks.

Consequently for any $w>0$, $I=[E-w,E+w]$,
$$
 \left\|P_E-\mathbb E_H\sum_j\frac{|I\cap C_j(H)|}{2w}\delta_{m_j}\right\|_{\rm TV}
 \le\frac{w}{2\sqrt{2\pi}\sigma}.
$$
Symmetric averaging gives a sharper error. For a probability density $g$ with integrable second derivative, the central second difference at displacement $u$ has $L^1$ norm at most $u^2\|g''\|_1$, by integrating against the triangular kernel. Integrating the two shifts from $0$ to $w$, dividing by $2w$ and taking half the resulting norm for total variation gives $w^2\|g''\|_1/12$. For the centered Gaussian of deviation $\sigma$ this derivative norm is $4\phi(1)/\sigma^2$, by splitting at the two inflection points. Conditioning on $K$ and pushing both scalar laws through the nearest-mark map proves the quadratic bound above. Thus the example below also has the stronger $O(N^{-1/4})$ error.

This time the matrix in the window is the **original** matrix H, not K. For example $w=N^{-7/8}$ gives an $O(N^{-1/8})$ transfer error with a window spanning order $N^{1/8}$ nominal bulk spacings. No theorem on the actual number of levels in that window is required. For interior cells the weights are the sums of adjacent gaps divided by $4w$. Cells meeting the boundary must be clipped, including those whose eigenvalues lie outside I. Thus proving convergence of this weighted measure to the proposed law is necessary and sufficient at the fixed energy. Convergence for an unweighted eigenvalue selected in the window would not by itself establish the assertion.

### A scale-exact uniqueness criterion

There is also an equivalence at windows comparable to $\sigma$. Fix any $b>0$. Suppose for each fixed rational h the preceding gap-weighted measure on the interval centered at $E+h\sigma$ with half-width b times $\sigma$ tends weakly to one common law. A single box width can leave a periodic ambiguity. This disappears if we have the same conclusion for one more width with irrational ratio to b. Indeed for a bounded continuous mark test, $h\mapsto P_{E+h\sigma}(f)$ is bounded and equi-Lipschitz. Any subsequential locally uniform limit has both moving averages constant, first at rationals then everywhere. Differentiating gives two incommensurable periods, forcing the function equal to the common constant. This proves convergence at E. Conversely locally uniform convergence on the displacement scale implies those averaged limits. This last converse concerns locally uniform convergence, not a bare pointwise hypothesis.

These statements concern the precise selection rule of [the random band matrix question](https://arxiv.org/abs/1807.03031). They do not derive the supersymmetric model or assume factorization of an eigenvector statistic from its surrounding gaps.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
