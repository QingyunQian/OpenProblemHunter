# Interface tests for supplied geometric residuals and a quantitative four-cell obstruction

The interface feasibility test permits arbitrary specified filling lists. For the four-cell GHZ residual with zero extra bulk terms, the best uniform error over ordinary nonnegative graph minimum cuts is exactly 1/7 bit. The lower bound also holds when the four contracted cuts are admissible. For arbitrary restricted lists the error can be zero.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9760#issuecomment-8112910208) identifies [Hayden, Headrick and Maloney](https://arxiv.org/abs/1107.2940) for monogamy and [the holographic entropy cone](https://arxiv.org/abs/1505.07839) for graph contractions and the prior obstruction.

## Geometry must specify more than the names of the cuts

Here is a characterization for cell geometries, including hidden cells and competition between extremal cuts. Fix the incidence of spatial cells, their admissible interfaces, and the rule assigning logical subsystems *before* testing the entropies. Interface means codimension-one measure, additive over faces. One class covered exactly consists of piecewise flat spaces with variable neck cross sections between chambers, with cuts along the neck sections. For a specified smooth metric one can instead supply actual areas. The two tests are different. This distinction prevents declaring an arbitrary list of entropies to be areas by defining a separate geometry at each cut.

Index states by $s$ and observed cuts by $B$. Compute
$$
 r_{sB}=S((V\sigma_s V^\dagger)_B)-S(\sigma_{s,B_1}^{(R^*)})
$$
using a specified optimal frame. Use natural logs. In the exact product decoding case this is $I_G/2$. The frame is additional data if the optimization has ties. For an intrinsic prediction at fixed geometry, first take the minimum and maximum of the recovered entropy over optimizers. They must agree, or, with tolerance, fit the same allowed interval of residuals. Indeed each optimizer gives a possible answer and the first entropy is fixed. In finite dimensions with fixed output spaces the optimizers of a continuous objective form a compact set. The following tests apply to both extremes simultaneously. If only the existence of a frame is intended one must select feasible optimizers, not interpolate disconnected sets of attainable values.

## Visible interfaces

For prescribed areas $a_{sB}$, a common finite positive $1/(4G_N)$ exists exactly when zero areas have zero residual and all positive-area ratios $r_{sB}/a_{sB}$ coincide and are positive. At absolute tolerance $\eta$ intersect the intervals $[(r_{sB}-\eta)/a_{sB},(r_{sB}+\eta)/a_{sB}]$ with the positive half-line, and test zero areas separately. This works also for independently computed backreacted surfaces.

For unknown areas the inverse question is more restrictive than positivity. Set $x_e=a_e/(4G_N)$ and $M_{Be}=1$ if the face $e$ separates $B$ from its complement. For fixed geometry repeat the same rows over all states. For prescribed linear variations $a_{se}=\sum_j L_{se,j}a_j$ with nonnegative weights, use $M_{sB,j}=\sum_{e\in\partial B} L_{se,j}$. Then the necessary and sufficient test for nonnegative interface data is
$$
 y\cdot r\ge0\qquad\text{for every }y\text{ with }M^Ty\ge0. \tag{1}
$$
The optimal uniform error is
$$
 \eta_*=\max_{M^Ty\ge0,\ \|y\|_1\le1}(-y\cdot r).
$$
Indeed face additivity gives $r=Mx$ with $x\ge0$. Conversely every such assignment is realized in the chamber model by taking disjoint product cylinders with flat transverse tori of the specified measure, connected by chambers with those boundary components. Omit zero faces. In dimension two the sections are circles. The local face construction asserts area for the chosen sections, without assuming every section is globally minimizing. For mandatory positive faces maximize their common lower bound subject to the same equations. If metric compatibility imposes further constraints they must also be imposed on $x$. The two formulas follow by separation of the closed finitely generated cone from the open error cube, whose support function is $\eta\|y\|_1$. They give a failure witness even from incomplete observations.

When all single and double cells are observed there is no search for simple adjacency:
$$
 x_{ij}=(r_i+r_j-r_{ij})/2.
$$
This follows by counting each face. Test nonnegativity, forbidden adjacencies, all single-cell sums and *every* remaining cut against these values. In particular higher cut identities cannot be dispensed with. For a fixed closed triangulated surface with cells the triangles, positive inferred lengths must additionally satisfy all strict triangle inequalities. This is also sufficient for a piecewise Euclidean metric, by gluing the Euclidean triangles along equal sides. If zero curvature is requested, require angle sum $2\pi$ at each interior vertex as well. Thus there is an explicit intrinsic metric test beyond a graph assignment.

## Hidden cells and quantum extremization

For each $s,B$ specify the admissible finite list of fillings $z$ of the hidden cells. Let $m_z$ be the resulting cut row and $b_{sz}$ the prescribed entropy of the bulk logical subsystem in that filling. In the classical minimal-area case set all $b$ to zero when optimizing. In the generalized entropy case minimize $m_z x+b_{sz}$. If interpreting the residual as *area alone*, the entropy subtracted by recovery must match the bulk entropy of the chosen filling. With this consistency requirement, enumerate one choice $z=z(s,B)$ per row and solve the simultaneous systems
$$
 m_z x=r_{sB},\quad (m_z-m_w)x\le b_{sw}-b_{sz}\ \text{for all competitors }w,\qquad x\ge0. \tag{2}
$$
In the generalized case discard choices with mismatched subtracted entropy. If testing just the total entropy formula instead, replace the equality by $m_zx=S(\widetilde\rho_{sB})-b_{sz}$. These distinctions matter at transitions. Necessity follows by choosing actual minimizers, sufficiency by reading the inequalities backwards. This finite union of polyhedra includes ties. It permits backreaction via state-indexed rows, shared area parameters or externally fixed metric families. A recovered entropy changing by itself need not imply metric backreaction. For an uncertainty $\delta$ in every generalized cost the minimizer stays fixed whenever its gap exceeds $2\delta$.

## Examples and stability

* Every nonnegative visible assignment has an exact code realization. Give each endpoint of a face a register. Put a pure pair of entropy $x_e$ on the face, append freely varying logical registers at the cells and apply arbitrary within-cell unitaries. Such a pair exists in finite dimension by varying its Schmidt spectrum from pure to uniform in dimension at least $\exp x_e$. Decoding undoes the local unitaries. For every logical state, including entangled ones, the entropy subtraction cancels precisely its restriction. Thus $r_B=\sum_{\partial B}x_e$ simultaneously.
* Replace all face pairs on four cells by one fixed four-party GHZ state. This is still complementary product decoding for every cut with trivial logical center. In bits every nontrivial residual equals one. Pair inversion gives six weights $1/2$, whose singleton sums are $3/2$. Take a fixed undirected graph with common nonnegative capacities, zero bulk terms and **all** hidden-cell fillings compatible with each terminal cut admissible. More generally we only need the four right-hand fillings constructed below to be admissible for a simultaneous choice of the three minimizing left cuts. This condition is additional to (2). In this class hidden classical minimum cuts fail to match GHZ exactly because they obey $r_{12}+r_{13}+r_{23}\ge r_1+r_2+r_3+r_{123}$. To verify this, label each vertex by its three optimal cut membership bits on the left. Map 000 to 0000, 110 to 1001, 101 to 0101, 011 to 0011, and every odd-parity input to 0001. The terminal labels realize the four right cuts. Each hypercube edge maps to distance one, so summing weighted distances proves the inequality. The GHZ violation forces uniform error at least $1/7$ bit even with arbitrarily many hidden cells. Indeed, if the maximum error is $\eta$, the left side is at most $3(1+\eta)$ and the right side at least $4(1-\eta)$. This lower bound is sharp over ordinary graphs: put capacity $2/7$ on every edge of the complete graph on the four terminals, with no hidden vertices. The singleton and triple cuts cost $6/7$ and the pair cuts cost $8/7$. More generally, for a common target $s\ge0$ the best error is $s/7$ by scaling. If terminal data differ by at most $\delta$ from that constant vector, the best error is between $\max(0,s/7-\delta)$ and $s/7+\delta$ by the triangle inequality.
* **Why admissibility matters.** In the [reviewer's example](https://github.com/OpenRSI-Foundation/physics-commons/issues/9760#issuecomment-8159050583) each of the six terminal edges costs $1/4$. A hidden vertex has a single edge of weight $1/4$ to terminal 1. For each pair allow only a filling agreeing with terminal 1, and for each singleton or triple allow only disagreement. Thus pair cuts cost $4/4$ and singleton or triple cuts cost $3/4+1/4$. All fourteen nontrivial cuts match exactly. The hidden vertex and terminal 1 have identical input membership bits, hence identical outputs under contraction, violating the required right-hand list. This example satisfies (2). Unrestricted bulk offsets also lie outside the lower bound.
* For a positive approximate result suppose the physical marginals and recovered logical marginals differ from the corresponding exact face-pair reference by trace distances $t,u$ in dimensions $d,D$. Then
$$
 |r_{sB}-m_Bx|\le f_d(t)+f_D(u),\qquad
 f_d(t)=h_2(t')+t'\log(d-1),\quad t'=\min(t,1-1/d),
$$
with $f_1=0$ and binary entropy in nats. This is the entropy continuity bound applied twice. Conversely (1) gives a lower bound on the discrepancies any such reference must incur. The dimension dependence matters. Small error at an optimizer does not by itself identify a common recovery frame or spatial incidence.

The criterion characterizes proportionality in the specified geometric classes, not the emergence of a unique manifold or the Einstein equations from a bare isometry. One absolute geometric calibration is needed to separate $G_N$ from a rescaling of all areas. For comparison with prior geometric-entropy proposals, the stabilizer restriction and graph entropy models see the README.
