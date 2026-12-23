# Stationary simple microscopic limits for box disorder by a boundary-layer transport

[PC-14877](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14877)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the uniform law in the question, at every fixed energy and every fixed positive disorder, microscopic point processes are tight, and all subsequential limits are stationary and simple. We give a quantitative translation bound valid even for shifts diverging more slowly than the cube root of volume. This gives necessary local structure without proving a nonzero intensity, the GOE law or absolutely continuous spectrum.

## Argument

### Statement

Let V be the number of sites of the cubic torus, with independent diagonal variables uniform on $[-a,a]$, $a=\sqrt{3}\lambda>0$. Fix E and write $\Xi_E=\sum_j\delta_{V(\lambda_j-E)}$. Any fixed positive constant in the unfolding can be absorbed in test functions. For compactly supported continuously differentiable f and bounded Lipschitz g we prove
$$
 |\mathbb E g(\Xi_{E+h/V}f)-\mathbb E g(\Xi_E f)|\le C |h| V^{-1/3}
$$
for $|h|\le V^{1/3}$ and large V. Constants may depend on the displayed tests, energy and disorder. The same holds for any fixed finite tuple of tests. This deals with a fixed energy, not a prior average over E. A rigid shift of all independent box variables alone would have a total variation cost of order one already for fixed nonzero h.

### A conditional spectral estimate

For any diagonal product disorder with marginal densities bounded by K, at a site i one has
$$
 \mathbb E_{v_i}\langle i,P_I i\rangle\le K |I|
$$
with $P_I$ the matrix spectral projection, holding the other variables fixed. Indeed the one-site diagonal resolvent is $(v_i-z-b)^{-1}$ with $\mathrm{Im}(z+b)>0$ in the upper half-plane. Its imaginary part integrates to $\pi$ over the real variable, giving the estimate by inversion (enlarge the interval first).

We also need this estimate with **the site itself frozen** and its neighbors random. Take a neighbor j. By the eigenvector equation, for a normalized eigenvector u with eigenvalue in a fixed compact interval,
$$
 u_i=(\lambda^{\rm eig}-v_j)u_j-\sum_{k\sim j,\ k\ne i}u_k ,
$$
where the superscript denotes the eigenvalue of u. Bound the square by a constant times the sum of the squared components on the right, using bounded potentials. Sum over an eigenbasis in I. Every site appearing on the right is distinct from i, so spectral averaging at those sites conditional on $v_i$ gives
$$
 \mathbb E[\langle i,P_I i\rangle\mid v_i]\le C|I| .
$$
In particular a feature of the single potential of probability w accounts for only $O(w|I|)$ expected local spectral mass. No delocalization assumption enters.

### Tapered flow

Put $w=V^{-1/3}$. Take a piecewise linear function b equal to one except on the two end intervals of width w in the box, decreasing linearly to zero at the endpoints. Move each independent potential v to $T_s(v)=v+s b(v)$, for s between zero and $h/V$. Since $|s|/w=o(1)$ the transformed densities are uniformly bounded with unchanged support. Their square-root density squared distance from the original uniform density is at most
$$
 \frac1{2a}\int_{-a}^a(1-\sqrt{1+s b'(v)})^2dv\le C s^2/w .
$$
Tensorization of the affinity and Cauchy–Schwarz bound product total variation by $C|s|\sqrt{V/w}$. At the final s this is $O(|h|V^{-1/3})$.

Simultaneously move the observation center to $E+s$. For $Z_s={\rm Tr}\, f(V(H_s-E-s))$ the derivative in trace is
$$
 Z_s'=V\sum_i(b(v_i)-1)\langle i,f'(V(H_s-E-s))i\rangle .
$$
Trace differentiation follows first for polynomials by cyclicity, then by uniform approximation of the derivative on the finite spectral range, including at crossings. The exceptional sites in the sum are selected by their own initial variable only, which is also a function of the transformed variable by monotonicity. Their probabilities are $O(w)$. The derivative is supported on an energy interval of width $O(1/V)$ in the sense of functional calculus. The frozen-site estimate therefore gives $\mathbb E|Z_s'|\le C V w$. Integration and the Lipschitz bound cost $O(|h|w)$. At the endpoint undo the change of law using total variation. This proves the estimate, including negative h.

### Limits

The one-site estimate summed over sites bounds expected counts on compact rescaled intervals by a constant times length, giving vague tightness. The translation estimate, for example with nonnegative f and the bounded Lipschitz extension of the Laplace test, implies stationarity of every limit. For simplicity here is a direct factorial-moment estimate. If N counts eigenvalues in I and $N_i$ counts those of the principal minor at i, interlacing gives $N-1\le N_i$. Thus
$$
 \mathbb E N(N-1)\le\sum_i\mathbb E (N_i\langle i,P_I i\rangle)\le V(V-1) K^2 |I|^2
$$
by independence and two applications of spectral averaging. For open rescaled intervals the bound passes to the limit by lower semicontinuity. Covering a compact set by overlapping intervals of length u costs $O(1/u)$ intervals and the probability of a double point tends to zero. The second moments also ensure first-moment uniform integrability on compacts. These conclusions allow Poisson or even empty limits and do not identify a sine process. For context see [the random band matrix survey](https://arxiv.org/abs/1807.03031).

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
