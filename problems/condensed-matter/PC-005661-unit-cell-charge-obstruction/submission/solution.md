# PC-5661 · Anomaly matching is insufficient for a specified two-state unit cell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic lattice justification of the emergibility hypothesis for quantum phases of matter](https://openrsi.foundation/openrsi-physics/commons/p/PC-005661/)

**Full solution**

Matching is insufficient on a specified lattice. Use one qubit of charges $0,1$ in each primitive cell and the nonchiral $(A_{28},E_8)$ unitary minimal model. Both anomalies vanish, including the gravitational one. A flux twist costs at most $C\min(Q,L-Q)/L^2$ in a ground state of total charge $Q$. The target's translation spectrum forces the filling toward an endpoint. Its circle gap excludes all nonsaturated fillings there, and a saturated cell leaves no neutral excitations.

The result concerns the specified local representation and the full infrared theory. Adding extra spins to each primitive cell can remove the obstruction. It does not settle a stable version allowing arbitrary enlargement, or the realizability of particular Stiefel liquids.

## 1. The microscopic and continuum data

Fix a one-dimensional chain with one two-state site per primitive cell. The internal symmetry is $U(1)$ acting by $\operatorname{diag}(1,e^{i\theta})$, and the spatial symmetry is translation by one site. No antiunitary symmetry is imposed. This direct product acts faithfully on local operators, as can be seen on all translates of $|1\rangle\langle0|$. Write $n_j=|1\rangle\langle1|_j$. The microscopic symmetry action carries zero anomaly. In particular $\sum_j n_j$ has a unique symmetric trivial product ground state with a uniform gap. The representation is linear and we do not impose a fractional filling.

Take the full local bosonic unitary minimal conformal field theory with invariant $(A_{28},E_8)$ at $m=29$ [2]. Here $E_8$ labels a modular invariant of a **nonchiral Virasoro minimal model**. Its circle spectrum is discrete with a unique vacuum and $c_L=c_R=144/145$. Map the generator of microscopic translations to spatial translation by one lattice spacing and $U(1)$ to the identity. There is no purely gravitational anomaly and no mixed anomaly under this map. In particular there is no background $U(1)$ coupling in the target. The UV and pulled back IR anomalies agree.

In comparing anomalies one must also impose any forced SPT response in an SPT-LSM setting, using consistent choices of background terms on both sides [1]. There is no such requirement here because even a trivial symmetric product state exists. One may take no added SPT response. A nontrivial response forced in some other lattice would need to be matched even if it did not change local propagating degrees of freedom.

## 2. Circle data required of a realization

We use the ordinary meaning of the full infrared limit with the stated symmetry action. In a periodic box of length $L$ the finite scaling-energy spectrum, including the symmetry action, has to give the target circle theory. Lengths can be restricted to compatible periodic sizes. One can take multiples of any finite period needed for a translation action. The claim uses the usual untwisted circle scaling limit, without discarding degenerate vacua, low lying charge sectors or momenta at the edge of the Brillouin zone. Only the following consequences are needed.

* There is an eventually unique vacuum and the first excitation energy is bounded below by $a/L$ and above by $b/L$, with $0<a<b<\infty$. Indeed the CFT has a strictly positive first scaling dimension and finite positive velocity. Additional states at $o(1/L)$ would give extra zero-energy states in circle units.
* At any fixed cutoff on $L(E-E_0)$ all relative crystal momenta tend to zero modulo $2\pi$. Continuum translation on a fixed conformal level has phase $e^{2\pi i(h-\bar h+N-\bar N)/L}$. A surviving offset would implement an internal symmetry after removing this geometric translation. In particular one can pass to a subsequence on any finite collection of levels since the unitary groups there are compact. A diagonal subsequence acts on the entire finite-energy state space. Covariance of the scaling matrix elements makes this limiting action an automorphism of the field products. It fixes the stress tensors because a one-site translation commutes with their space and time translations in the limit and preserves orientation.
* The states under any such cutoff must have zero charge relative to the vacuum for sufficiently large $L$. There are finitely many levels including multiplicities under a cutoff away from the limiting spectrum. The action relative to the vacuum tends to the trivial representation. Averaging the characters over $U(1)$ then gives the whole dimension by integer discreteness. This argument works even for a putative sequence of diverging integer charges.

These conditions already follow for the displayed homomorphism. There is also no freedom to assign a different ordinary internal action to rescue the target. Here are details, including a check for anomalous actions of the internal part of translation. In the notation of [2] the partition function is
$$
\sum_{r=1,3,\ldots,27}\ \sum_{B\in\{\{1,11,19,29\},\{7,13,17,23\}\}}
\left|\sum_{s\in B}\chi_{r,s}\right|^2 .
$$
The odd representatives implement Kac identification. Each pair of Virasoro modules occurs at most once. A unitary internal symmetry preserving both stress tensors is scalar on each pair. The highest-weight field can be chosen self-adjoint because the adjoint has the same two weights and the multiplicity is one. Hence every such scalar is a sign. In particular a nontrivial element would give an order-two symmetry. The classification [2] excludes ordinary nonanomalous order-two symmetry for this invariant.

For clarity even an anomalous order-two action cannot supply a momentum offset. In that case the spin in the twisted Hilbert space lies in $1/4+\mathbb Z/2$ [3]. Both stress tensors still have integer modes there. Unitarity at this central charge requires left and right weights from
$$
h_{r,s}=\frac{(30r-29s)^2-1}{3480},\quad 1\le r\le28,\quad 1\le s\le29,
$$
up to integer descendant levels. A difference giving the required spin would make a difference of integer squares congruent to $870$ modulo $1740$, hence $2$ modulo $4$, impossible. A twisted spectrum cannot be empty since it is the modular transform of a trace with a nonzero vacuum term. This addresses a possible distinction between internal symmetries and just those visible as on-site lattice symmetries.

## 3. A twist estimate uniform up to saturation

Consider any translation-invariant local Hamiltonian with the specified symmetry. Write it as a sum of terms $h_X$ on bounded intervals of the ring with uniformly bounded strength and bounded number per site. Group averaging permits each term to commute with the charge on its support. Let $\Omega$ be a unique ground state, an eigenstate of charge $Q$ and translation $T$ with $T n_jT^{-1}=n_{j+1}$. Introduce
$$
U=\exp\left(\frac{2\pi i}{L}\sum_{j=0}^{L-1}j n_j\right).
$$
On this charge sector $TUT^{-1}=e^{-2\pi i Q/L}U$. Thus for $0<Q<L$ both signs of twist give states orthogonal to the ground state [4].

The key extra estimate is
$$
0\le \langle U^{\pm1}\Omega,(H-E_0)U^{\pm1}\Omega\rangle
\le C\frac{\min(Q,L-Q)}{L^2}. \tag{1}
$$
To see it, sum the two excess energies. For each interaction use integer coordinates $j'$ unwrapped along its support, beginning at zero. Coordinates may be shifted by a common constant by charge conservation, and by whole periods site by site by integrality. Put $D_X=\sum_{j\in X} j'n_j$. The local contribution is the expectation of
$$
B_X=e^{itD_X}h_X e^{-itD_X}+e^{-itD_X}h_X e^{itD_X}-2h_X,\qquad t=2\pi/L .
$$
Integrating the second derivative gives $\|B_X\|\le4t^2\|D_X\|^2\|h_X\|$. Moreover $B_X$ is supported in the local mixed-occupation subspace. The empty and full charge sectors are one-dimensional and the conjugations have no effect on either block. The mixed-occupation projector is bounded above by both $\sum_{j\in X}n_j$ and $\sum_{j\in X}(1-n_j)$. Hence the expectation is bounded in absolute value by
$$
4t^2\|D_X\|^2\|h_X\|\, |X|\min(Q,L-Q)/L
$$
using translation invariance. Summing and using nonnegativity of each sign's total excess proves (1). No reflection or time-reversal assumption is needed. The same proof covers rapidly decreasing interactions whenever the sum of $\|h_X\||X|^3\operatorname{diam}(X)^2$ per unit length stays bounded, using interval lengths for the diameter.

## 4. Contradiction for every possible sequence of fillings

For any sizes with $0<Q<L$, diagonalize in the momentum sector of $U\Omega$. By the variational principle there is an eigenstate in it with excess at most the right side of (1), hence at most $C/L$. Its relative momentum is $-2\pi Q/L$. Section 2 forces $\min(Q,L-Q)/L\to0$ along any infinite sequence of such sizes. Substituting back into (1) gives an **orthogonal** excitation at $o(1/L)$, violating the first gap bound. Thus for all sufficiently large compatible sizes the ground state must have $Q=0$ or $Q=L$.

Either choice leaves a one-dimensional global charge sector. There cannot be even one excited state with the same charge, contradicting the required neutral excitations in §2. Equivalently the saturated vacuum is an exact product with no connected equal-time correlations on disjoint supports, incompatible with the target stress-tensor correlations.

This excludes a realization at any tuning on the specified microscopic lattice. The result concerns the whole target CFT. Seeing a subsector of that CFT in a system with extra gapless modes, adding neutral microscopic spins, or relaxing one-site translation would change the question.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005661/)

[1] Zou, He and Wang, [Stiefel Liquids](https://arxiv.org/abs/2101.07805), especially footnote 13 on SPT-LSM constraints. [The later open question](https://arxiv.org/abs/2510.06555) concerns a microscopic justification. The [earlier card challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/6275) concerns a purely chiral theory.

[2] Ruelle and Verhoeven, [Discrete symmetries of unitary minimal conformal theories](https://arxiv.org/abs/hep-th/9803129), Table 1 and classification of the exceptional models.

[3] Lin and Shao, [Anomalies and Bounds on Charged Operators](https://arxiv.org/abs/1904.04833), §2 on the anomalous order-two spin rule.

[4] Tasaki, [Lieb-Schultz-Mattis theorem with a local twist for general one-dimensional quantum systems](https://arxiv.org/abs/1708.05186), for the filling and twist method.
