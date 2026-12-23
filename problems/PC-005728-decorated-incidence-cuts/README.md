# A vertex chart identity and a restricted scalar-form obstruction on Gr(2,4)

## Revised result

The frame kernel evaluates to the supplied tree tensor after normalization. This is a rewriting. The obstruction concerns only universal purely C-dependent scalar top forms on Gr(2,4). A general graph-space construction without tree inputs and a higher-valence planar equivalence remain open.

### Conventions and the precise planar subcase

Fix increasing vertex and edge orders, increasing pivot pair $(a,b)$, and lexicographic columns with component 1 before 2. Orient the residue by pivot equations, remaining column equations, then momentum equations in column-major order. Transport that order under pivot changes, including the parity of any permutation. Opposite momentum on a sewn edge uses the sign on its unprimed spinor. Work on the smooth transversal locus with one total momentum delta removed per connected component. Degenerate strata without a unique regulated limit need additional cycle or distribution data.

There is a limited positive comparison with [the on-shell diagram construction](https://arxiv.org/abs/1212.5605). For a black vertex with pivots 1,2 the matrix $(I\mid(u,v)^t)$ has cyclic minors $1,-u,-v$. With the stated orientation its form is $d\log u\wedge d\log v$. The superconstraint $\delta^{0|8}(L\eta)$ transforms by $(\det R)^4$ since there are four fermion flavors. Thus the two-negative component gives the numerator used in the normalization. At a white vertex use the Fourier-dual chart with the dual ordering. More generally orient a trivalent network with a single outgoing or a single incoming line at each vertex. In homogeneous edge weights the vertex scalings have exponent matrix the signed incidence matrix with the external endpoints omitted. For each component with an external leg, root a spanning tree at an external endpoint. The columns of the tree up to that endpoint give a square minor of determinant $\pm1$ by peeling leaves. This proves full rank and a primitive quotient lattice. A closed component instead has constant scalings in the kernel. Gauge-fix these tree weights to one, ordering gauge variables first and taking the minor sign in the wedge. The remaining weights are logarithmic quotient coordinates.

For a directed acyclic planar network, take the linear vertex equations in a forward boundary-measurement convention: each outgoing variable is a weighted sum of incoming variables, with one term at a split. Use the same edge signs on bosons and fermions and the conventional boundary sign $(-1)^{\#\text{ sources strictly between endpoints}}$ when converting path sums to ordered minors. Internal elimination in topological order is unit triangular. For the dual equations eliminate in reverse order, using transposed weights. Thus the bosonic inverse determinants and fermionic determinants are each one in this gauge. The remaining equations are precisely path sums, by induction on the last edge. For example a merge with coefficients $u,v$ followed by a split with coefficients $s,t$ gives transfer matrix $(s,t)^t(u,v)$. Internal scaling removes one parameter, leaving $us,vs,t/s$ with unit log Jacobian up to the declared orientation. This comparison is limited to the stated trivalent linear sewing. We withdraw a general equivalence for loops or higher-valence tree recursion. The scaling argument below does not address [kinematically decorated gravity forms](https://arxiv.org/abs/1604.03479), [larger graph varieties](https://arxiv.org/abs/2512.25005), or a general obstruction within dimensionless massless theories.

## A normalized chart identity

Work on the complex cut, with algebraic deltas as residue constraints and a fixed ordering for the residue orientation. Write the two spinor matrices of an $m$-valent vertex as $L,\widetilde L$ of size $2\times m$, all legs outgoing. Suppose $L$ has rank two and choose pivot columns $a,b$. Use a point $C$ of $\operatorname{Gr}(2,m)$ with $C_{ab}=I$ in that chart. Let $R$ be a $2\times2$ frame. For an auxiliary cyclic ordering set

$$
 \Omega(C)=\frac{\bigwedge_{j\ne a,b} d^2C_j}
 {\prod_{j=1}^m (j\,j+1)_C},\qquad
 P(L)=\prod_{j=1}^m\langle j\,j+1\rangle .
$$

The product $d^4R\,\Omega(C)$ evaluated with
$\delta^{2m}(L-RC)\delta^4(C\widetilde L^t)$
gives exactly

$$
 \frac{(\det L_{ab})^4}{P(L)}\,\delta^4(L\widetilde L^t).
$$

Indeed the pivot fixes $R=L_{ab}$, the other columns give $(\det R)^{-(m-2)}$, the two momentum columns give $(\det R)^2$, and the cyclic minors give $(\det R)^m/P(L)$. This accounts for the frame factor that would otherwise change the little-group weights.

Compute the stripped tree tensor $T_v$ for every assignment of the incident states from the specified vertices, including contact terms, statistics and any color tensors. Multiply the chart kernel by

$$
 T_v\,P(L)/(\det L_{ab})^4 .
$$

One may first cancel cyclic minors using $L=RC$ on the incidence space; auxiliary cyclic poles are removable. Use the parity-exchanged chart when $\widetilde L$ has rank two instead. In particular these choices resolve the two three-point branches. Generic open charts determine the rational form, with rank-degenerate limits taken as residues or by deformation of the same cut. If an input distribution itself needs a prescription on an excess intersection, supply that prescription as part of the cut. The output does not prescribe a product of ill-defined delta distributions.

## Graph space, state sums and residues

Use the product of the vertex Grassmannians with frames, impose equality of the paired edge spinors with opposite momenta (for example $L'=-L$, $\widetilde L'=\widetilde L$ on that edge), and divide by one internal $\mathbb C^\times$ per edge. Include the induced null-cone measure $d^2\lambda_e\,d^2\tilde\lambda_e/{\rm vol}\,\mathbb C^\times$ with the same normalization as the cut. Equivalently pivot this scaling by setting one nonzero spinor component to one and include its Faddeev–Popov factor. Impose the linear vertex incidences above. Each equation can be implemented by a Poincaré residue. The support is the union of the resulting components with nonzero state-summed weight. In polynomial elimination saturate the pivot denominators before taking closures and account for cancellations in the sum. Retain the original integration cycle on unlocalized edge variables.

Contract the decorations with the physical dual pairings on internal state spaces, including the crossing phases in the chosen spinor convention and the fermionic signs. This makes the product horizontal after the little-group quotient. Eliminating just the auxiliary vertex variables is a triangular residue calculation with the Jacobian already computed. It leaves the original product of trees and conservation distributions on the identical internal measure, **before** integrating any remaining parameter. Redundant overall momentum conservation is stripped once per connected component. Changes of pivot and auxiliary ordering therefore agree after incidence reduction. Any further cut residue agrees as well, including multiplicities when branches coalesce by a regulated limit. One must not trace over an unintegrated positive-dimensional fiber. Finite fibers can be pushed down by summing local inverse Jacobians, with a sheet selector if the contour chooses only one.

## Why a scalar external form alone fails

Consider two four-scalar contact theories with ordered stripped vertices $1$ and $s_{12}$, realizable using distinct species and a derivative on fields 1 and 2. For generic momentum-conserving four-point data the ordinary incidence requires the row space of $L$ to lie in the plane and the row space of $\widetilde L$ in its annihilator. Both have dimension two. Thus the plane is forced to be $L$ in $\operatorname{Gr}(2,4)$. Any two scalar forms depending only on this plane with those evaluation constraints have ratio a function of $L$ alone; the common Jacobian cancels. Keeping $L$ fixed and scaling $\widetilde L$ by a common nonzero factor preserves the constraints but multiplies $s_{12}$ by its square. This contradicts that ratio. The example can equally be used as a subamplitude with marked cut legs. Allowing spinor decorations, additional flag data or modified evaluation maps is substantive. This only obstructs a universal undecorated scalar form under these constraints.

Related work on [poles at infinity](https://arxiv.org/abs/1812.11185), [nonplanar BCFW](https://arxiv.org/abs/2208.02262) and [graph forms](https://arxiv.org/abs/2610.10041) motivates distinguishing the form from its image.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
