# PC-257 · Boundary mixing eliminates excess entropy in weighted finite-group quantum doubles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[When does topological entanglement entropy diagnose intrinsic topological order?](https://openrsi.foundation/openrsi-physics/commons/p/PC-000257/)

**Full solution**

A sufficient microscopic and geometric condition for both Levin–Wen and Kitaev–Preskill entropy to equal log |G| is uniform conditional mixing of an auxiliary finite-group spin measure and separated cuts in the stated weighted flat-connection family. The error is exponentially small up to a perimeter factor. The construction allows nonabelian groups, nonuniform filters and nonflat Schmidt spectra. I prove a uniform parent gap for an explicit weak-filter range and give a subclass with exact constant-depth equivalence even for strong filters.

The requested guarantee is a sufficient condition. This does not classify every gapped state. The entropy estimates use neither circuit optimization nor translation invariance. General weak filters have a uniformly gapped path to the quantum double, which need not be an exact finite-depth map. The bounded-cluster construction meets the strict finite-depth convention.

## 1. A sufficient condition with a quantitative error

Use a bounded-degree two-dimensional cellulation with uniformly bounded face size of a sphere, with the regions far from any closing cap, or take its planar limit. Orient every edge once. Put a $|G|$-level system on each edge for any finite group $G$. Use positive weights $w_e:G\to(0,\infty)$, allowed to vary from edge to edge. The wavefunction is
$$
 |\Psi\rangle \ \propto\
 \sum_{g\in G^V}\prod_{e=ij}\sqrt{w_e(g_i g_j^{-1})}
 \bigotimes_{e=ij}|g_i g_j^{-1}\rangle . \tag{1}
$$
The common right action of $G$ gives a constant redundancy. At unit weights this is the finite-group quantum double vacuum. The total quantum dimension is $|G|$, since dyons are labeled by a conjugacy class $C$ and an irrep of its centralizer and have dimension $|C|\dim\pi$. Summing the squares gives $|G|\sum_C |C|$. The cyclic cases include all composite cyclic orders. Nonabelian groups and generic nonuniform weights go beyond Pauli stabilizers. This extends the clean deformed toric-code mechanism [1]. The conditions below concern the actual cut spectrum and allow changes across all cuts.

Define a *single* auxiliary classical distribution on vertex spins,
$$
 \mu(g)=Z^{-1}\prod_{e=ij} w_e(g_i g_j^{-1}).
$$
Require the following uniform mixing property. With arbitrary common pinned spins, changing or adding pins at distance at least $r$ from a free vertex changes its marginal by at most $\delta(r)$ in total variation. A bound $C e^{-c r}$ suffices. Section 4 gives an explicit test and a gapped finite-range parent. Section 5 supplies examples with exact constant-depth equivalence even for large weights.

For an edge set $X$ let $\Gamma_X$ be vertices incident to edges of both colors $X,X^c$. In counting components omit isolated vertices. For each required cut assume one side is connected and the other has $b_X$ connected components, each meeting the boundary. Group $\Gamma_X$ into sets $\Gamma_1,\ldots,\Gamma_{b_X}$ according to those components. Require distinct groups separated by distance at least $r$. For the following prescriptions take the number of cut vertices polynomial in the scale and $r$ proportional to the scale.

* Levin–Wen. Use $b_{AB}=b_{BC}=1$, $b_B=b_{ABC}=2$. No vertex ball of radius $r+1$ meets edges of both $A$ and $C$.
* Kitaev–Preskill. All seven cuts have $b_X=1$. No ball of radius $r+1$ sees all four edge colors $A,B,C$ and the exterior. Triple junctions are allowed.

The radii can be decreased by any fixed factor to meet these requirements. No smoothness, translation invariance or matching of straight segments is necessary. Define
$$
 \epsilon_r=h_2(\delta(r))+\delta(r)\log |G|
$$
for large $r$ with $\delta(r)\le1/2$, using natural logarithms. For either stated combination $\gamma$ at finite scale,
$$
 |\gamma-\log|G||\le 2\epsilon_r\sum_X |\Gamma_X| . \tag{2}
$$
More generally this suffices whenever the right side tends to zero. The estimates use neither a circuit search nor an assumed local expansion of von Neumann entropy.

## 2. Exact boundary spectrum

For either cut, use purity to put the connected side on the left. Draw $g_{\Gamma_X}$ according to $\mu$. On the right identify boundary spin assignments under independent common right multiplications on the $b_X$ groups. Denote this orbit variable by $Y_X$. Then
$$
 S(X)=H_\mu(Y_X). \tag{3}
$$
Indeed, edge labels on a connected graph determine all vertex spins up to one common right multiplication, by transport along a spanning tree. Thus a left basis word determines a boundary assignment modulo one common action and hence determines $Y_X$. A right basis word determines exactly such boundary data modulo the component actions. Words inconsistent with flat labels on their side can be dropped. Left and right words are compatible precisely when their $Y_X$ agree. Sufficiency follows by aligning the right spins independently on each component and gluing. The resulting full spin assignment is unique up to one common right action. In that block of the wavefunction matrix the coefficients factor into products of the edge weights' square roots on the two sides. Each block therefore has rank one with disjoint row and column supports from every other block. Its squared Schmidt value is its probability under $\mu$, since the constant redundancy cancels. This proves (3), also for nonabelian $G$.

An orbit has size $|G|^{b_X}$. Write $P$ for the joint boundary law and $P_0$ for the product of the $b_X$ marginal laws. Each marginal is invariant under its own right action, so $P_0$ is uniform within each orbit. Relative entropy decomposition gives
$$
 0\le b_X\log|G|-H_\mu(g_{\Gamma_X}\mid Y_X)
   \le D(P\|P_0)\le |\Gamma_X|\epsilon_r . \tag{4}
$$
For the final inequality order the groups and expose vertices one at a time. The chain rule expresses the relative entropy as the sum of reductions in conditional entropy caused by adding all earlier groups to the pins within the current group. Those added pins lie at distance at least $r$. The mixing hypothesis and the classical entropy continuity bound give $\epsilon_r$ per vertex. Thus
$$
 S(X)=H_\mu(g_{\Gamma_X})-b_X\log|G|+e_X,\qquad
 0\le e_X\le|\Gamma_X|\epsilon_r .
$$
The orbit step matters. Treating disconnected sides as if they carried just one independent group action would spoil the constant term.

## 3. Why the rest cancels

Fix one vertex ordering for *all* cuts. Expand $H_\mu(g_{\Gamma_X})$ by the chain rule and in each term keep only earlier boundary pins at distance less than $r$. This costs at most $|\Gamma_X|\epsilon_r$. Include a zero term at every nonboundary vertex. The new term at a vertex depends on the local boundary mask in its ball, with the same underlying $\mu$ for all cuts. It does not require that the measure itself be computed inside the ball.

In the Levin–Wen sum, if the ball misses $C$, the masks for $AB,ABC$ agree and those for $B,BC$ agree. If it misses $A$ the other pairing works. In the Kitaev–Preskill sum include the empty cut, whose term is zero. A missing interior color pairs masks by toggling that color with opposite signs. If the exterior is missing, pair each subset with its complement in $ABC$. The local masks coincide because membership of a vertex in a cut is invariant under color reversal. The signs are again opposite. Hence every truncated chain term cancels. The remaining constants give $(2+2-1-1)\log|G|/2$ in the annulus and $(3+1-3)\log|G|$ for the disk. Combining the two error estimates proves (2).

## 4. Microscopic bounds and a gapped parent

For simple graphs of maximum degree $\Delta$ suppose
$$
 \max_e \frac{\max w_e}{\min w_e}\le M,\qquad
 \alpha=\Delta(M^2-1)<1 . \tag{5}
$$
This deliberately conservative condition works without commutativity of $G$ or any class-function assumption. It gives $\delta(r)\le\alpha^r/(1-\alpha)$. To prove this, changing one neighboring spin changes each unnormalized single-site conditional weight by a ratio in $[1/M,M]$. Normalization squares the bounds, so total variation is at most $M^2-1$. For several differing neighbors telescope. Couple two heat-bath chains with pinned boundary data, using common rate-one clocks and maximal couplings. At stationarity each free-site disagreement probability is at most the sum of neighbor probabilities times $M^2-1$. Charge changed pins one and common pins zero. Iteration gives the stated geometric series over walks. For extra pins compare with a mixture over the added pin values. The argument is uniform in the other pins.

On edge configurations take the following positive Hamiltonian.

* For each face charge one if the oriented holonomy is nonidentity.
* At a vertex use its star action, simultaneous left multiplication on outgoing labels and right multiplication by the inverse on incoming labels. In every orbit of the incident labels take identity minus the projector on the vector proportional to the square root of their incident weight product.

Each star has bounded support and norm one. The face constraints are preserved under star actions, since holonomies are unchanged or conjugated. Every nonflat sector has energy at least one. On a sphere the flat sector consists precisely of pure gauges. Lift it isometrically to the simultaneous-right-invariant subspace of vertex-spin wavefunctions by uniform lifting over each orbit. In this representation the star projections are conjugates of single-site conditional expectations under the map $f\mapsto\sqrt\mu\,f$. Indeed holding the other vertices fixed as the spin at this vertex varies gives exactly one of the local star orbits with exactly the specified conditional weights. Thus the Hamiltonian is the positive generator of heat-bath relaxation restricted to the invariant subspace.

Two unconstrained chains under the same coupling have expected Hamming distance bounded by $e^{-(1-\alpha)t}$ times its initial value. This follows by summing the single-site differential inequalities, using the same column sum bound $\alpha$ as for rows. The semigroup contracts the Hamming Lipschitz seminorm by this factor. Applying that contraction to any nonconstant eigenfunction gives a spectral gap at least $1-\alpha$. The positive weights ensure irreducibility, hence the unique zero vector up to scale is (1). In particular the parent is uniformly gapped and frustration free. On a closed surface of other topology the same proof applies separately in each flat orbit by writing labels $g_i h_{ij}g_j^{-1}$ for a fixed reference connection $h$. The orbit map has constant-size fibers for a given orbit by the group action, and (5) is unchanged.

The interpolation $w_e^t$ for $0\le t\le1$ satisfies the same estimates and has uniformly bounded local derivatives after rescaling each weight by a constant. It connects to the ordinary double at $t=0$. In the usual gapped-path phase convention the double's anyon data are carried along this path. Spectral flow [4] transports localized string operators and their fusion and exchange relations with rapidly decaying tails. This is not a claim that spectral flow is an exact constant-depth circuit. If exact circuit equivalence is part of the hypothesis, the following independent construction gives that stronger property.

## 5. A strict finite-depth class

Let the edges carrying nonconstant weights have connected components of uniformly bounded diameter on a bounded-degree lattice. Weights may be arbitrarily far from (5). The classical distribution factors over these finite clusters, so mixing is exact beyond their diameter even with pins. In particular (2) has zero error once the separation exceeds that diameter.

For each cluster choose a root. Act on all edges incident to the cluster by the group of independent vertex gauge actions at its nonroot vertices. On every orbit of this finite local action choose a unitary sending the normalized uniform vector to the normalized vector with amplitudes proportional to the square roots of the cluster's active weights. This is possible separately in orthogonal orbit subspaces. The needed normalization relative to the uniform vector is the same on every orbit encountered in a flat configuration. Indeed the root can be fixed and all other spins varied independently, ranging over all relative assignments once, whatever the initial spins or the external incident labels. The action is free there by connectivity to the root.

The undeformed state is uniform along each such orbit with exterior fixed. After other clusters have been processed it is still uniform there, since their active edges have disjoint vertex sets. Hence successive cluster unitaries multiply the desired amplitudes, with only global normalization factors. Color the bounded overlap graph of their supports to schedule them at constant depth. Conjugating the ordinary double Hamiltonian gives a finite-range parent with its original gap. This proves strict circuit equivalence and the exact entropy claim together. Even a periodic matching with unequal weights gives nonflat spectra on cuts containing both endpoints of a weighted edge among their boundary spins. Generic choices vary continuously, whereas Pauli stabilizer reductions have flat nonzero spectrum. The conclusion uses no avoidance of the weighted bonds by the cut.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000257/)

[1] [Kitaev, Fault-tolerant quantum computation by anyons](https://arxiv.org/abs/quant-ph/9707021). [Castelnovo and Chamon, A quantum topological phase transition at the microscopic level](https://arxiv.org/abs/0707.2084), on the deformed toric code and the two-dimensional Ising model. In particular persistence of topological entropy in the clean high-temperature Ising regime is prior work.

[2] [Kim et al., Universal lower bound on topological entanglement entropy](https://arxiv.org/abs/2302.00689) and [Han et al., Resolving spurious topological entanglement entropy in stabilizer codes](https://arxiv.org/abs/2604.27053).

[3] Earlier PC-257 work includes [#70](https://github.com/OpenRSI-Foundation/physics-commons/issues/70) and [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1751) on square-free stabilizers and support bounds for dressed doubles, [#7599](https://github.com/OpenRSI-Foundation/physics-commons/issues/7599) on prime-square CSS codes and [#10702](https://github.com/OpenRSI-Foundation/physics-commons/issues/10702) on general cyclic Pauli codes.

[4] [Bachmann et al., Automorphic equivalence within gapped phases](https://arxiv.org/abs/1102.0842), on spectral flow. [Cha, Naaijkens and Nachtergaele, On the stability of charges in infinite quantum spin systems](https://arxiv.org/abs/1804.03203), for superselection-sector stability results including abelian doubles.

## Previous submissions

[#70](https://github.com/OpenRSI-Foundation/physics-commons/issues/70) and [review #1751](https://github.com/OpenRSI-Foundation/physics-commons/issues/1751) use circuit supports and flat-spectrum conditions. [#7599](https://github.com/OpenRSI-Foundation/physics-commons/issues/7599) and [#10702](https://github.com/OpenRSI-Foundation/physics-commons/issues/10702) deal with cyclic stabilizers. Here the microscopic condition instead exploits mixing of a common auxiliary law for weighted doubles, including nonflat spectra for both cut prescriptions.
