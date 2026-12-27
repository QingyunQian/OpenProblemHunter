# A uniform gap on an explicit interval of the kagome dimer–RVB interpolation

**PC-007697 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result and conventions

For the Hamiltonian in the corrected problem, in units of its positive projectors, the four-dimensional ground space has gap **at least $3/4$ throughout $99/100\le\theta\le1$**. The estimate is independent of both periods on compatible tori large enough for the local stars to be ordinary kagome stars. It does not reach the RVB endpoint.

Here and below the dimer projectors use the zero-energy convention of Sec. V.A of [Schuch, Poilblanc, Cirac and Pérez-García](https://arxiv.org/pdf/1203.4816v3). In particular on the permitted triangles the hexagon penalty is the projector onto the difference of the two configurations related by the resonance move, with **unit** oriented singlets. This is the equal-amplitude flip convention. The negative operators in Appendix C describe the moves. A literal unnormalized $|01\rangle-|10\rangle$ used as a unit vector in a swap would fail to give that projector. The proof only needs the action on the valid neighboring triangles and positivity on their complement. We use the penalty $I-Q_j(\theta)$ of the problem.

## Commuting penalties below the dimer terms

Represent a site by the two triangle ends meeting there. One carries a spin and the other carries the vacancy $2$. Call the choice of occupied end an arrow. This is exactly the four-state space at $\theta=1$. On any triangle the valid subspace consists of the empty triangle and the three possibilities for two occupied ends with their prescribed singlet. The orthogonal validity projections $V_a$ commute. In the two-qutrit description they act on disjoint triples of ends and respect the one-spin condition. The triangle penalties are $I-V_a$, and the vertex penalties already vanish.

For a hexagon $f$, let $V(f)$ be the product of the six neighboring triangle validity projections. On that sector the resonance $U_f$ toggles the two ends along the side in each of these triangles, using the oriented singlet basis. It leaves the other ends unchanged in occupation. This is the arrow permutation of Appendix C, Figs. 19–20. In the four-state basis of a valid triangle the permutation adds a fixed weight-two binary word to the even occupation word. Each sign from singlet ordering is included in the basis. In particular two such permutations commute. The simultaneous action around a hexagon respects the one-spin condition because both ends at each affected site toggle.

Use the auxiliary penalties
$$
p_a=I-V_a,\qquad p_f=V(f)(I-U_f)/2
$$
with zero extension of the second expression away from $V(f)$. These are commuting projections. Each flip preserves every validity sector, and where two flips are both enabled their permutations commute on every shared triangle. A hexagon term in the question dominates $p_f$ because it acts as this projector in the valid sector, which therefore reduces the self-adjoint term, and is positive elsewhere. This replacement can enlarge support to the twelve sites in the six triangles. All comparisons below allow this enlargement.

The joint kernel of the auxiliary penalties has dimension four. With all triangles valid there is one normalized spin assignment for each allowed arrow pattern. The difference of two patterns is a cycle on the honeycomb graph whose vertices are triangles and whose edges are kagome sites. A pattern exists because the number of edges is a multiple of twelve, so the incidence equations for even incoming parity have consistent total parity on this connected graph. Resonances generate the boundaries of honeycomb faces. The orbits are therefore labeled by $H_1(\mathbb T^2,\mathbb F_2)$, with one equal superposition per orbit. Each is killed by the original dimer terms.

For a tile $j$ with central hexagon $f$, its projector $Q_j(1)$ is exactly $V(f)(I+U_f)/2$ on that tile. To see this, fix the arrows on the six outer tips. Each internal triangle gives one binary equation relating two consecutive inner arrows. Consistency leaves two choices, exchanged by the central flip. Boundary spins at tips occupied from outside are free. In the tensor contraction of Fig. 8 the six boundary qutrits select precisely these tip choices and free spins. The two allowed interior configurations occur with equal coefficients in the oriented basis, since their numbers of internal dimers coincide at fixed tip data. Hence contraction spans exactly the indicated symmetric sums. In particular $Q_j(1)$ commutes with all the auxiliary penalties and the four torus states lie in the product of the tile ranges.

## Conditioning on a tile

Put $R_j=\operatorname{ran} Q_j(1)$. Equation (12) gives $P_\star(\theta)=D_jP_\star(1)$, where $D_j$ acts by $|+\rangle\langle+|+\theta|-\rangle\langle-|$ on each of the twelve label qubits and by identity on the spins. For $\theta>0$ the pseudoinverse prescription makes $B_j(\theta)$ the inverse of $D_j:R_j\to R_j(\theta)$ on its image. Indeed the two star maps have identical kernels, so the projector $P_\star(\theta)^+P_\star(\theta)$ can be removed immediately to the right of $P_\star(1)$.

Let $c=(1+\theta^2)/2$, $z=(1-\theta^2)/(1+\theta^2)$. In $D_j^2/c^{12}=\prod_v(I+zX_v)$ the $X_v$ flip arrow labels. Any flip set of odd incidence on an internal triangle has zero compression to $R_j$, by parity. The inner flips $x\in\mathbb F_2^6$ specify the six tip flips uniquely as $y_i=x_{i-1}+x_i$ modulo two. Each compressed Pauli has norm at most one. Consequently the squared singular values of the restriction of $D_j$ lie in $c^{12}[1-\delta,1+\delta]$, where
$$
\delta=\sum_{x\ne0} z^{|x|+|y(x)|},\qquad
\beta=\frac{1-\delta}{1+\delta}.
$$
Throughout our interval $\delta<1$. Polar identification of $R_j(\theta)$ with $R_j$ now makes $B_j$ a positive factor $s_j F_j$ on $R_j$, with $s_j\ge1$ its least singular value (since $D_j$ is contractive) and
$$
I\le F_j\le\beta^{-1/2}I.
$$

## The comparison including support changes

All star penalties commute with the deformed terms because $B_j$ vanishes on the orthogonal complement of $R_j(\theta)$. Any sector with an invalid star costs at least one. Work on the remaining sector after the polar identifications. Restrict the commuting auxiliary projections to $\bigotimes_j R_j$, still writing $p_i$. Write $S_i$ for the original star support and $T_i\supseteq S_i$ for all tiles meeting the auxiliary support, including the six triangles for a flip. We can use $|T_i|\le w=12$. Let $F_T=\bigotimes_{j\in T}F_j$, with identities elsewhere.

On this sector the original compressed deformed term dominates $F_{S_i}p_iF_{S_i}$ by positivity, the endpoint comparison, and $s_j\ge1$. This operator need not commute with filters on $T_i\setminus S_i$ after replacing the original term by $p_i$. For that reason **enlarge before replacing**. The actual deformed term $A_i$ acts on $S_i$ only. Thus with $E=T_i\setminus S_i$,
$$
\beta^{-|E|}A_i\ \ge\ F_E A_i F_E\ \ge\ F_{T_i}p_iF_{T_i}.
$$
The positive spectrum of $F_{T_i}p_iF_{T_i}$ lies in $[1,\beta^{-w}]$ by passing to $p_i F_{T_i}^2p_i$ on the range. Write $\pi_i$ for its support projector. We have $H_L(\theta)\ge\beta^w\sum_i\pi_i$ on the valid sector. The sum of these projectors has the four-dimensional kernel obtained by applying $(\bigotimes_j F_j)^{-1}$ to the endpoint kernel, since the extra factors outside each $T_i$ are invertible and commute with $p_i$. Those same four states are killed by the actual terms, by undoing their filters on $S_i$.

## Bounding pairs

For two overlapping auxiliary supports let $U=T_i\cup T_k$. The operator $F_U(p_i+p_k)F_U$ has positive eigenvalues at least one by commutativity of the endpoint projections and $F_U\ge I$. Its kernel equals that of $\pi_i+\pi_k$ by the same extra-factor argument. On the other hand
$$
F_U(p_i+p_k)F_U\le \beta^{-2w}(\pi_i+\pi_k).
$$
Indeed each term acquires at most $\beta^{-w}$ from factors outside its own support, and its own norm is at most $\beta^{-w}$. This proves a lower bound $\beta^{2w}$ on the positive spectrum of $\pi_i+\pi_k$. Squaring gives
$$
\pi_i\pi_k+\pi_k\pi_i\ge -(1-\beta^{2w})(\pi_i+\pi_k).
$$
Disjoint pairs have nonnegative anticommutator. A tile meets at most twelve triangles, the six inside it and at most one additional triangle per tip. Each such triangle borders three hexagons. Thus at most $12+36=48$ enlarged penalties touch a tile, and each penalty overlaps at most $576$ others. Squaring $\sum_i\pi_i$ and using the pair inequality now proves the full gap lower bound
$$
\beta^{12}\big[1-576(1-\beta^{24})\big].
$$
It suffices to evaluate at $\theta=99/100$ since $z$ decreases and the bracket is positive there. The attached rational check enumerates the 64 allowed flip masks and confirms that the displayed bound exceeds $3/4$.
