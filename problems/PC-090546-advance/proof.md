# An antiferromagnetic Gaussian assignment lowers the literal routing ratio to 8.517

[PC-90546](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90546) · [Prior result #4921](https://github.com/OpenRSI-Foundation/physics-commons/issues/4921) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ba92da1f5956a7cfce49e4c8042fb0abc75996c0/problems/PC-090546-switching)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For random cubic graphs on the full grid, limsup E[W/P] ≤ 8.517 and W ≤ (1.246+o_P(1)) nL. This improves 8.54 and 1.275 in #4921. The exact ratio remains open.

## Argument

Retain the cut-switching comparison of [#4921](https://github.com/OpenRSI-Foundation/physics-commons/issues/4921) and the restored trips of [#4709](https://github.com/OpenRSI-Foundation/physics-commons/issues/4709). We replace the absolute-cost construction. No path decomposition is needed for this new construction. For grid compilation context see [arXiv 2607.10274](https://arxiv.org/abs/2607.10274).

### Restored trips to stationary neighbors

Orient each edge and assign the tail the task of visiting the head at home. For each vertex take the box of its own and its outgoing neighbors' homes, with b the sum of side lengths. Then $W\le6\sum b+o(nL)$ uniformly. Indeed serve one star at a time, returning the center home, with all other labels restored afterwards. For at most four planar points some cyclic order has length twice the sum of coordinate ranges. Of three cyclic orders, at most one alternates the lower and upper pairs in each coordinate. Avoid those orders.

For clarity, as in #4709 subdivide into tiles of side comparable to $\sqrt L$ with the first rows and columns as connected roads. Serve all edges incident to road labels separately by restored trips at cost $O(nL/\sqrt L)$. For each remaining star move its center to a nearby road by an endpoint transposition restoring intermediates, travel on roads between positions near each neighbor in the chosen order, then return. At each stop a short out-and-back chain of swaps along a simple path ending adjacent to the home, followed by the two-CNOT mark there before reversing that short chain, costs $O(\sqrt L)$ including the mark. Only road labels change positions on the long trips. They need not end at their original road locations since all their edges have been served. The initial move puts one such label at the center's former home and the inverse endpoint transposition puts the center back. Thus all nonroad labels are restored between stars. Road travel uses Manhattan distance plus $O(\sqrt L)$ per leg. Every swap costs three. A final permutation is allowed.

### Two fields for layout, a third for direction

For fixed radius R take two independent Gaussian averages with coefficients $2^{-j/2}/\sqrt{1+3R/2}$ at distance $j\le R$, as in #4921. Apply the normal CDF to obtain the two coordinates. Independently use a third field with coefficients $(-1)^j$ times those above. Orient **from higher to lower third field**. Break ties arbitrarily. At fixed R all but a vanishing fraction of cubic neighborhoods are trees with high probability. Conditional on the graph, bounded local statistics concentrate since disjoint neighborhoods use independent randomness and only $O_R(n)$ pairs overlap. Grid rounding costs $o_{\mathbb P}(nL)$ in aggregate by first using fixed fine square bins with matching asymptotic capacities, filling the vanishing fraction of excess labels arbitrarily, and sending the mesh to zero. Each home affects boundedly many ranges.

On tree neighborhoods in the large R limit each field has variance one, neighbor correlation $\rho=2\sqrt2/3$ for layout and $-\rho$ for direction. Different neighbors have correlation $5/6$ for both. These follow by counting the two sides of an edge and noting that the mean of the three neighbors converges in mean square to $\pm\rho$ times the central field, by cancellation on interior shells. The three outgoing differences thus have common correlation
$$
 u=(1+2\rho+5/6)/(2+2\rho).
$$
The probability of three outgoing edges equals that of zero and tends to $q=1/8+3\arcsin(u)/(4\pi)$. Expand the three positive-sign indicators and use sign symmetry and the bivariate Gaussian sign identity. One and two outgoing edges each have probability $1/2-q$.

Let $a=\arccos((1+\rho)/2)/\pi$, $b=\arccos(11/12)/\pi$, $z=(1-\rho)/(\pi(1+\rho^2))$. For transformed standard normals of correlation c the mean absolute difference is $\arccos((1+c)/2)/\pi$ by comparing both to an independent normal. The expected two-coordinate box costs in units of L for one, two and three visits are at most $2a,2a+b,3b+2z$. For two visits the range is half the three pair distances summed. For three, take the three-neighbor range first. In the limiting normal law their average is $\rho$ times the central variable X, so adding the center costs at most $|\Phi(X)-\Phi(\rho X)|$ per coordinate. Its expectation is $(\pi/4-\arctan\rho)/\pi\le z$ by the planar Gaussian angle. Direction choices are independent of the layout fields. Thus
$$
 W/(nL)\le6[q(3b+2z)+(1/2-q)(4a+b)]+o_{\mathbb P}(1)<1.246+o_{\mathbb P}(1).
$$
All radius limits are taken after the large-grid limit. Auxiliary randomness proves existence of a layout.

By the expansion and switching bound of #4921, $W\le9.2P-0.1nL+o_{\mathbb P}(nL)$ and $P=\Omega(nL)$ with high probability. At the crossing with our absolute bound the ratio is at most $9.2(1.246)/(1.246+0.1)<8.517$. The deterministic comparison $W/P\le18$ from #4709 permits passage to expectation. The accompanying rational enclosures use Machin's formula, the alternating atan series after half-angle reduction and monotonicity.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
