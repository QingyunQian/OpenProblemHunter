# A subadditive operator bound on von Neumann entanglement growth

For [PC-13389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13389) write $s_t=\mathbb E S_1(t)$ in nats for the product input. Write $b_m$ for the expected entropy of the normalized Choi vector of a fresh block of $2m$ brickwork layers, grouping all input references with the outputs on their own side of the cut. All these quantities stabilize on a sufficiently long finite interval with the bond parity fixed, by cancelling gates outside the backward cone of the crossing gates. We obtain

$$
\ln\frac{q^2+1}{2q}
\le\liminf_t\frac{s_t}t\le\limsup_t\frac{s_t}t
\le\lim_m\frac{b_m}{2m}=\inf_{m\ge1}\frac{b_m}{2m}
\le \ln q-\tfrac12 G_q.
$$

Here $G_q>0$ is the explicit two-node expression below. Moreover the last deficit can be taken to be $1/4+o(1)$ as $q\to\infty$. Thus the deficit of the normalized product-input rate from one is of order $1/\ln q$ at large $q$, even taking subsequential rates separately. This does not prove convergence of the product-input rate or its exact value.

## Composition by local Bell measurements

Fix a fresh block unitary $U$ and a pure input with arbitrary ancillary systems. Prepare the normalized Choi vector of $U$ as an independent resource. Bell-measure each actual input site with its corresponding Choi reference site, using a local generalized Pauli error basis. These measurements are local with respect to the spatial cut. Conditioned on the outcomes the state on the remaining wires is $U P$ applied to the input, with $P$ a tensor product of one-site Paulis up to transposes and phases. Indeed contraction with each normalized Bell bra contributes the corresponding matrix divided by $q$. Outcomes are uniform, independent of $U$ and the input. Average entropy across the cut cannot increase under these local measurements by concavity on the opposite marginal.

The block distribution is invariant under right multiplication by $P$. For each site absorb its factor into the first Haar gate touching it, commuting past earlier disjoint gates. Untouched sites need only a local output rotation. Averaging gives, for an independent input,

$$
\mathbb E S_{\rm out}\le\mathbb E S_{\rm in}+ b_m.
$$

Take the input to be the Choi state of the previous $2l$ layers, keeping its references untouched. This proves $b_{l+m}\le b_l+b_m$. Fekete's lemma proves the asserted operator limit. Feeding product inputs gives $s_{2m}\le b_m$ and the extra layer costs at most $2\ln q$ by subadditivity and Araki–Lieb. Even blocks retain the starting parity.

For the lower bound, the two-copy Haar average sends a swap on one side of a crossing gate to $q/(q^2+1)$ times the sum of the two neighboring cut swaps, by tracing against identity and both-site swap. Each backward path encounters at least $t-1$ crossings and starts from purity one. Use $S_1\ge-\ln\operatorname{Tr}\rho^2$ and Jensen. This is the usual annealed purity estimate. See [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975) and [Zhou and Nahum](https://arxiv.org/abs/1804.09737) for context on random circuits and operator entanglement.

## An evaluable deficit

Exactly one gate in a two-layer block crosses the cut. Gates before and after it on either side are local input and output unitaries and preserve its operator entropy. Set $M=q^2$. Reshape this Haar unitary by putting the first output and first input indices on the row and the second pair on the column, obtaining $T$. The squared Schmidt coefficients of its Choi vector are the eigenvalues of $TT^\dagger/M$. Let $X$ be a uniformly picked eigenvalue of $TT^\dagger$ with the Haar gate also random. Then $\mathbb E X=1$ and $b_1=2\ln q-\mathbb E X\ln X$.

Write $m_k=\mathbb E X^k$. The [unitary Weingarten formula of Collins and Śniady](https://arxiv.org/pdf/math-ph/0402073) gives, for fixed $k\le M$ and a $k$-cycle $\gamma$,

$$
m_k=M^{-1}\sum_{\sigma,\tau\in S_k}
q^{c(\sigma)+c(\gamma\sigma)+c(\tau)+c(\gamma\tau)}
{\rm Wg}_M(\sigma^{-1}\tau),
$$

where $c$ counts cycles. Indeed contractions of the first subsystem indices include the cyclic shift from the trace, while the second subsystem indices have no shift, on both inputs and outputs. In particular $u=m_2=2M/(M+1)$. To evaluate $v=m_3$ the Weingarten weights on identity, transpositions and three-cycles are respectively $M^2-2,-M,2$ divided by $M(M^2-1)(M^2-4)$.

Let $s=(v-u)/(u-1)$ and $x<y$ be the roots of $z^2-sz+s-u=0$. These straddle one since the polynomial is negative there. Both are positive since $v>u^2$ by strict moment Cauchy–Schwarz (the spectrum law has more than one positive value by full Haar support). Put

$$
G_q=\frac{y-1}{y-x}x\ln x+\frac{1-x}{y-x}y\ln y.
$$

The two-point distribution here matches the first three moments by the defining polynomial. The cubic matching $z\ln z$ and its derivative at both nodes lies below this function on the positive axis by the Hermite remainder, since the fourth derivative is $2/z^3$. At zero use continuity. Taking expectations proves $\mathbb E X\ln X\ge G_q>0$. For example the normalized upper bound at $q=4$ is approximately $0.8569184$. Run `python3 moments.py` for rational permutation sums and floating illustrations.

## Large local dimension

For completeness the one-gate correction has an elementary limit. With $k$ fixed, $c(\sigma)+c(\gamma\sigma)\le k+1$ by the transposition length triangle inequality. The Weingarten estimates $O(M^{-k-|\pi|})$ with identity asymptotic $M^{-k}$ leave precisely the diagonal pairs attaining equality. Here $|\pi|=k-c(\pi)$. These geodesic permutations are the noncrossing partitions in cyclic order, counted by the Catalan numbers (see [Collins and Nechita](https://arxiv.org/pdf/0905.2313) for the permutation formalism). Hence the mean spectral law tends by moments to the parameter-one Marchenko–Pastur density $\sqrt{(4-z)/z}/(2\pi)$ on $(0,4)$, whose moments follow by a beta integral. Compact support of the limiting law ensures determinacy. The bounded second moments give uniform integrability for $X\ln X$. The integral of $z\ln z$ against that density equals $1/2$ by differentiating the beta integral. Applying the factor $1/2$ for two layers gives the stated $1/4$.

The contribution here is the upper bound by composable finite blocks on the original averaged von Neumann entropy. We use standard Haar integration and make no novelty claim for the one-gate limiting distribution.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
