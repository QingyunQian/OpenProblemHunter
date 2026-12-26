# Restrictions on the support and residuals of MOD-q facets

Let $w_{xy}$ be the input probabilities and use the bipartite graph of positive weights. Scores are successes, maximized. The classical optimum is below one. The following are exclusions for PC-6978. They do not require an SDP tightness assumption.

* **Both faces.** If the alternating cycle sums in any edge-containing component generate a proper subgroup of $\mathbb Z_q$, neither the classical nor either quantum optimum defines a facet. This does not even require equality of optimal values.
* **Local face.** Under no quantum advantage, any vertex of positive degree at most two rules out a local facet. At degree two with equal weights at least $q\lfloor q/2\rfloor$ joint cells on one edge vanish throughout the local maximizing face. In particular two settings on either side suffice for the exclusion.
* **Quantum faces as well.** A weighted path criterion below gives a second family of simultaneous exclusions, including full-subgroup examples at prime $q$.

All statements are relative to the full normalized nonsignalling affine space, with the input labels kept. To see why a forced cell zero suffices, note that the uniform behavior has score $1/q$, strictly below the local maximum since the deterministic scores are nonconstant and average to $1/q$. Nonconstancy follows by changing a single joint interaction contrast on a positive edge. The uniform-on-winners nonsignalling behavior has score one. Their appropriate convex mixture is strictly positive in every cell on any score hyperplane strictly between $1/q$ and one. Thus the cell equation is independent. In the first claim even without a common optimum, the quantum value is less than one for an inconsistent game, as verified below.

## Cycle sums and a local random postprocessing

Negate Bob's label so the winning constraint is a difference. Relabel by translations at vertices to make a spanning tree in the selected component have zero labels. Every remaining edge label is a signed cycle sum. Let $H$ be the subgroup they generate. Choose a representative $r_c$ in every coset $c$ and draw an independent uniform $h_c\in H$ for each coset, with this random table shared by the parties. Map any output $u$ of the component to $u-r_{[u]}+h_{[u]}$. Other components are unchanged.

Within a coset all differences are preserved. A cross-coset output pair was losing and now wins with probability $1/|H|$. This transformation is available in all three correlation models and passes to the closure. Hence at optimum every positive edge of that component has zero cross-coset probability. A proper subgroup forces a cell zero. In particular a tree component needs no separate argument.

Here and below the elementary vector model for a quantum strategy associates to each input $v$ the unit vector $U_v=(P_v^j\psi)_j$ in a direct sum. Use projective measurements by dilation. Equivalently for general effects $E_v^j$ first take the tuple $(E_v^j\psi)_j$, then append missing norm in a separate private space for each vertex. For the latter version one needs orthogonality of different outcomes **within** the same measurement as well. This is obtained by appending a Gram matrix
$$
 [\delta_{ij}\langle E_v^i\rangle-\langle E_v^i\psi,E_v^j\psi\rangle]_{ij}
$$
in that private space. It is positive by compressing the diagonal outcome projections using the isometry $u\mapsto(\sqrt{E_v^j}u)_j$. Thus there are orthogonal components summing in squared norms to one, preserving every opposite-party inner product. This works for commuting operators and for limits by compactness of finite Gram matrices. After permuting components according to an edge label, half the squared vector difference is the edge loss. If all edges won with certainty the vectors would agree along the tree and be invariant under a nonzero cyclic shift on an inconsistent chord. The latter is impossible since the shifted vector is orthogonal to the original. At least one component is inconsistent since classical value is below one.

## A two-dimensional quantum perturbation

Return to the sum convention. Fix a Bob input $y$. Consider two optimal deterministic strategies with Alice lists $\alpha^0,\alpha^1$. Suppose **both** distinct answers $b_0,b_1$ are best replies at $y$ to **each** of these lists. For any $x$ define
$$
 d_i(x)=[\alpha^i_x+b_0=f(x,y)]-[\alpha^i_x+b_1=f(x,y)] .
$$
No quantum advantage implies $d_0(x)=d_1(x)$ at every positive neighbor.

Indeed share a two-qubit Bell pair. Alice normally measures the computational basis and uses her list indexed by the bit. Bob does the same at every input except $y$, where he measures the plus/minus basis and outputs $b_0,b_1$ respectively. Each diagonal branch still has optimal score because the two choices at $y$ tie. Rotate just Alice's basis at $x$ by $\theta$, using first vector $(\cos\theta,\sin\theta)$ and second $(-\sin\theta,\cos\theta)$. At $xy$ the conditional success changes by
$\sin(2\theta)(d_0(x)-d_1(x))/4$.
On all other edges from $x$ the loss is at most $\sin^2\theta$ per edge, since only mismatched bits can hurt. Thus a nonzero difference gives strict improvement at sufficiently small angle of the right sign. This argument uses an actual tensor-product strategy.

## Applying the perturbation at degree two

At a leaf every classical maximizer wins that edge. At degree two with unequal incident weights the heavier edge always wins, because Bob can optimize his answer independently at this setting. For equal weights let the two answers requested by the neighbors be $r_i=f(x_i,y)-\alpha_{x_i}$, and let $D$ collect $r_2-r_1$ over optimal Alice lists. Opposite nonzero residues $d,-d$ cannot both occur. Otherwise translate the Alice outputs and oppositely translate Bob's outputs separately in the two strategies to put their answer lists in the forms $(0,d)$ and $(d,0)$. Both Bob answers tie in each list, yet at $x_1$ the two contrasts are $1,-1$. This also forbids the self-opposite nonzero residue for even $q$, by using two translated copies of one strategy.

There are at most $\lfloor(q-1)/2\rfloor$ allowed nonzero differences. In a classical optimum Bob must choose one of the two requested answers. Hence the residual $\alpha_{x_1}+b_y-f(x_1,y)$ lies in $\{0\}\cup D$. Each absent residue rules out $q$ cells. A mixture attaining the maximum uses only maximizing deterministic strategies. The same argument works with the two parties interchanged.

## Path certificate valid also for quantum faces

Gauge a set of consistent edges to label zero, with the remaining edges carrying nonzero differences. For each remaining edge $e$ fix a path $P_e$ of zero edges between its endpoints. Write $p_e$ for success on $e$ and $l_i$ for loss on a zero edge. Endpoints are opposite parties, so equality of their outputs and success on $e$ are disjoint events in the same distribution. Consequently
$$
 p_e\le\frac12\|U_{e^-}-U_{e^+}\|^2
 \le\left(\sum_{i\in P_e}\sqrt{l_i}\right)^2 .
$$
For positive allocations $a_{ei}$ with $\sum_{e:i\in P_e}a_{ei}<w_i$ on every zero edge and $w_e\sum_{i\in P_e}1/a_{ei}\le1$, weighted Cauchy gives $\sum_e w_ep_e\le\sum_i(\sum_e a_{ei})l_i$. The constant strategy attains the zero-edge weight. Every maximizing strategy wins all zero edges, giving the asserted exclusion. On a single inconsistent cycle the sufficient strict condition is $w_e\sum_{i\ne e}1/w_i<1$ with $e$ the exceptional edge. Even equality suffices on this cycle. If a path loss is positive, equality in the vector triangle and weighted Cauchy steps would require at least two nonzero, positively collinear consecutive differences of unit vectors, impossible by strict convexity. These examples may have cycle sum 1 at any modulus.

The general dense, full-subgroup question remains open. The degree-two exclusion alone concerns the local face because its use of a deterministic best reply does not extend to all quantum optimizers.
