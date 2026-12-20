# PC-2265 · Exact memory from saturated columns in a truncated SU(2) gauge theory

**Answer.** At fixed spin cutoff, a narrow energy density in a chaotic energy range and a fixed center sector do not force convergence to the sector Gibbs prediction. For every half-integral or integral cutoff $J=j_{\max}\ge1$ there are preparations with the **same entire energy distribution** and the same center flux whose boundary laws have total variation distance one for all times. Each is at least $1/2$ away from the matching Gibbs law, for arbitrarily large exteriors. These preparations can be placed at any interior bulk energy density in the sense made precise below. Thus the worst-case residual dependence is exactly one. There is no universal decay rate under the stated preparation conditions.

This uses the ordinary hard representation cutoff, i.e. compression of the Kogut–Susskind plaquettes to Peter–Weyl spins $0,1/2,\ldots,J$. It holds at any fixed finite positive coupling. We take “in a chaotic part of the spectrum” as a condition on the energy window, as distinct from imposing a separate ergodicity or typicality promise on the initial state within that window. Our construction does not classify level statistics or claim that generic states retain the memory.

## 1. The vanishing corner

Use a square torus. In the physical spin-network basis the links carry spins and the vertices carry invariant tensors. Identify incident representations with outgoing ones by SU(2) duality. A vertex with all four links at $J$ admits the normalized intertwiner obtained by coupling north and east to $2J$, south and west to $2J$, and these two to zero. Fix that vector at the vertex.

A fundamental plaquette touching the north-east pair changes each touched link according to $j\otimes\frac12$. Both output spins must be $J-1/2$ after compression. At this corner the two fundamental endpoints are contracted invariantly. The other two incident link ends are spectators. Hence the corner map on the touched pair is equivariant, so the total spin of that pair is preserved. Equivalently the spectators still have total spin $2J$ and Gauss' law requires the new pair to have that spin. Its maximum is $2J-1$. The plaquette annihilates this vector. Exactly the same holds at the south-west corner of the vertex, with either loop orientation. This argument includes the conjugate trace. Any additive identity in the magnetic energy is kept as a scalar.

Call a vertical column with this condition at every vertex a wall. Every plaquette immediately to its right contains the north-east pair at the lower wall endpoint. Every plaquette immediately to its left contains the south-west pair at the upper wall endpoint. Thus **every** plaquette incident on the wall vanishes. The electric energy is scalar on each fixed link label. The other plaquettes act away from wall vertices and leave their incident labels and intertwiners fixed. The wall subspace is invariant and, by self-adjointness, reducing. No approximation in the coupling or time is involved.

## 2. A fixed measurement and two preparations

Use an even $L\times L$ torus sufficiently large and put walls at columns $-1,1$. Work in the $(+,+)$ electric center sector. Center parities are the products of $(-1)^{2j}$ on links crossing the two dual cycles. On column zero let the vertical link from row $y$ to $y+1$ have spin $t_y$, alternating 0 at even $y$ and 1 at odd $y$. Both horizontal links have spin $J$. At every central vertex the vertical pair couples to 1, as can the horizontal pair, and the two couple to zero. All plaquettes touching these vertical links vanish. The alternating pattern therefore defines a reducing subspace $\mathcal W$ within the physical center sector. Existence with the required global parities is also shown below.

Take a small fixed disk about the central vertex $(0,0)$, cutting the four incident links, ordered east, west, north, south. For any state supported in $\mathcal W$ and its one-step vertical translate, respectively, the measured laws at every time are

$$
p_0=\delta_{(J,J,0,1)},\qquad p_1=\delta_{(J,J,1,0)}.
$$

Translation preserves the sector by Gauss' law, commutes with $H$ and hence gives identical spectral probabilities, including degeneracies. The matching Gibbs law $g$ is translation invariant in the given sector. The event for the first star and its translate by one are mutually exclusive since they demand incompatible spins on their shared vertical link. Thus the first event has Gibbs probability at most $1/2$. The same argument applies to the second. In particular

$$
\|\overline p_0-\overline p_1\|_{\rm TV}=1,\qquad
\|\overline p_i-g\|_{\rm TV}=1-g(\operatorname{star}_i)\ge1/2.
$$

This uses the physical Gibbs trace prescribed in the question, without conditioning it on the walls. It also works for any translation invariant microcanonical window in the sector. The equal mixture of a state and its translate, or arbitrary weights $p,1-p$, realizes the corresponding convex combination of the two laws at the same spectral distribution. A coherent superposition realizes it as well because the boundary outcomes distinguish the two reducing subspaces. For distinct weights $p,p'$ the distance is $|p-p'|$. One may instead place the central link at a chosen crossing of a fixed larger cut to retain a distinguishing marginal.

## 3. Energy placement with a full dynamical exterior

A fully frozen torus alone would not establish the energy-window assertion. We show a stronger spectral inclusion. For an energy interval $I$, let $N_H(I)$ count eigenstates with multiplicities in the specified sector and let $I^{+d}$ be its enlargement at both ends by $d$. For constants $A,B$ independent of $L$ and $I$,

$$
N_{H|_{\mathcal W}}(I^{+AL})\ \ge\ e^{-BL}N_H(I).
\tag{1}
$$

This loses only a surface term in the logarithm of the count. In energy density the enlargement is $O(1/L)$.

Delete all terms touching the five columns $-2,-1,0,1,2$, including the electric terms on links leaving the strip. Denote the resulting operator by $H_0$ with a consistent scalar convention. The fixed cutoff and coupling bound the norm of every local term. Thus $\|H-H_0\|\le a L$ for a constant $a$. Both operators reduce on $\mathcal W$. In the sector the ordered eigenvalues move at most $aL$ by the min-max principle.

To compare multiplicities for $H_0$, fix the spin labels on the two rows of dangling horizontal links from the exterior to the strip (one list along each side). Fix also the exterior contribution to the transverse center parity on a reference row. The unchanged terms act only on the exterior spin-network labels and tensors. With the dangling labels fixed, the vertex intertwiner spaces on opposite sides are independent factors. This follows directly from the spin-network basis, with one invariant tensor per vertex and one common representation label per link. A plaquette wholly outside cannot change the exterior parity on the reference row, since it crosses the dual line zero or twice. Consequently each such block acts as an exterior matrix tensored with the identity on the compatible strip fillings. The latter dimension is at most $\exp(BL)$ since there are only $O(L)$ links and vertices of bounded local dimension.

Every nonempty block has a filling of the two-wall kind. For each side write $l_y$ for its prescribed exterior horizontal spin at the transition column $-2$ or $2$. The other horizontal spin there is $J$. Pick the vertical spin $s_y$ in $\{J,J-1/2\}$ by requiring

$$
s_{y-1}+s_y+J+l_y\in\mathbb Z.
$$

Either starting value is allowed. The cycle closes since $\prod_y(-1)^{2l_y}=+1$ and $L$ is even. This is sufficient for a singlet. The spin interval of $s_{y-1},s_y$ has minimum at most $1/2$ and maximum at least $2J-1\ge J$. The interval of $J,l_y$ has minimum at most $J$ and maximum at least $J$. The parity condition aligns their unit steps, so the intervals share an allowed spin. Changing the starting value interchanges both choices throughout that column, toggling the transverse parity. Choose one such seed to achieve the required sector, since the two walls and the central pattern are already fixed. The horizontal parity through the walls is positive because $L$ is even. This constructs an admissible filling for every exterior block without changing its exterior action.

It follows block by block that the restricted $H_0$ retains at least $e^{-BL}$ of the multiplicities in any interval. Apply the ordered eigenvalue bound first on the full sector and then on $\mathcal W$ to obtain (1) with $A=2a$.

Thus any sequence of sector energies at a chosen bulk density has wall eigenstates within $O(1/L)$ in density. If a narrowing energy window contains exponentially many states in the volume, its enlarged version retains the same leading entropy density in the wall subspace (at least that of the original window). Pure superpositions in the enlarged window are allowed and need not be stationary. The translation construction works for every such superposition. A sudden preparation can start with the walls pinned and then remove the pins: projections onto the specified link and vertex sectors are gauge invariant. Only the stated unpinned Hamiltonian governs the subsequent evolution.


## 4. General preparations and the role of typicality

For any density matrix $\omega$ in the sector, let $D_E$ denote the spectral projections including full degeneracies and let $\Pi_b$ be a boundary projector. Exactly

$$
\overline p_\omega(b)=\operatorname{Tr}\omega\, X_b,\qquad X_b=\sum_E D_E\Pi_b D_E .
$$

For support in a shell $I$, the maximum preparation distance in that shell equals the largest spectral diameter on the shell of $\sum_{b\in S}X_b$, over subsets $S$ of the finite outcome set. This follows by maximizing the defining event difference over two states. In the shells just constructed it reaches one even with identical energy distributions.

A different conclusion for typical preparations is compatible with the example. If a pure state is Haar sampled in a shell of dimension $d$, the expected long-time law is the microcanonical law $p_{\rm mc}$. Its expected TV deviation from that law is at most

$$
\tfrac12\sqrt{(|\mathcal B|-1)/(d+1)},
$$

where $\mathcal B$ is the set of possible stars. Indeed on the shell $0\le X_b\le I$. The pure-state second moment $(I+\mathrm{Swap})/[d(d+1)]$ bounds the variance by $p_{\rm mc}(b)(1-p_{\rm mc}(b))/(d+1)$. Sum square roots and use Cauchy-Schwarz. For a fixed reference Gibbs law add $\|p_{\rm mc}-g\|_{\rm TV}$, with the energy matching prescription used for that comparison. Ensemble equivalence would require its own control. A level-spacing diagnostic in an energy range does not impose Haar sampling, remove the wall subspaces or establish strong ETH. If one instead selects a particular irreducible chaotic block with the walls excluded, this is a different preparation restriction and no relaxation rate within it is inferred here.

## 5. Checks and scope

The [exact check](verify.py) contracts the two fundamental endpoints into a singlet and evaluates the Clebsch–Gordan sums into the allowed lower link spins, in all-outgoing conventions. Overall nonzero link factors are immaterial. For $J=1,3/2,\ldots,7/2$ all maximal-spin corner entries vanish, and a lower-spin control is nonzero in every case. It also checks every compatible dangling list through height six for both seeds. Small fully frozen tori use a wall on every other column. On $4\times4$ at $J=1$ the sum of link Casimirs is 56, center $(+,+)$, and the two translated eigenstates have exactly the two star laws above. Since each plaquette kills them, no diagonalization is required. See [output](check_output.txt) for other sectors and sizes. Equation (1) uses only two walls and does not rely on these fully frozen examples.

[Noncommuting charges](https://arxiv.org/abs/2306.00054) and [thermalization in a discrete non-Abelian gauge model](https://arxiv.org/abs/2611.26695) provide the question's context. [Ciavarella et al.](https://arxiv.org/abs/2502.03533) discuss fragmentation from large electric representations. [Spin-network work](https://arxiv.org/abs/2305.05950) studies gauge-theory scars and cutoff choices. Here the corner zero is an exact representation-theoretic consequence of a **fixed hard cutoff**. The construction gives an explicit center-preserving strip insertion with an energy-shell count and boundary-law separation. It does not carry over by this argument to the untruncated theory or to quantum-group fusion rules.

