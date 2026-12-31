# PC-11692 · An inhomogeneous counterexample for transportable DHR sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are bulk anyons complete invariants of 2D phases with gappable boundaries?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

**Partial result**

Partial result for inhomogeneous systems. Disjoint finite planar toric-code patches of unbounded inradius have only the vacuum irreducible transportable cone sector, exact Haag duality and uniformly gapped unique disk terminations. Nevertheless any putative uniform preparation from a product has contractive localization error at least $1/(1+\sqrt2)$ on one of three strings or loops at arbitrarily large scales. Identical added chains give both systems nonzero correlations at arbitrarily large distances.

Every individual sample contains spatial cuts and arbitrarily large code patches. A translation-invariant distribution of such samples cannot substitute for translation invariance of a state. This example leaves the classification of homogeneous phases and the Kim–Ranard axioms open.

## 1. Scope of the partial result

I give a counterexample for transportable cone-localized DHR sectors when no bulk homogeneity is imposed. The comparison is with the site product, and uses a uniform notion of quasi-local preparation on the whole plane. A growing finite patch can support local toric-code experiments without a corresponding superselection sector transportable throughout this material. A charge that can be placed in every cone must in particular be placeable on either side of a single cut. A uniform preparation would have to work in every arbitrarily large patch. The distinction suggested in [2, §4] can be made quantitative in a gapped model with a unique disk state.

## 2. Lattice and all its boundaries

Partition the vertices of $\mathbb Z^2$ by taking the products of two partitions of $\mathbb Z$ into finite intervals. Require unbounded interval lengths in both directions. For example, take successive lengths $1,2,3,\ldots$ in each direction away from the origin. Alternatively put independent cuts on each axis with probability $1/2$ per gap. Almost surely all intervals are finite and arbitrarily long intervals occur in both coordinates, by independent disjoint trials at each fixed length. This gives a stationary ergodic law under the two translations since it is the product of two independent Bernoulli shifts in their respective directions. All arguments below are for fixed realizations.

Put a qubit on every edge. Edges between rectangles are pinned in $|0\rangle$. In each rectangle take the planar toric code. Use terms
$$
 (I-A_v)/2,\qquad (I-B_f)/2,\qquad
 A_v=\prod_{e\ni v}X_e,\quad B_f=\prod_{e\in\partial f} Z_e
$$
on the retained edges and unit faces. Stars at a boundary use only retained edges. All terms commute, with uniformly bounded range, norm and degree. There are finitely many local interaction patterns. Every connected component is a planar cell complex with no holes. The star rank is $V-1$, and face boundaries are independent of rank $F$ over $\mathbb F_2$ by planarity. Since $V-E+F=1$, the combined rank is $E$. The simultaneous plus eigenspace exists because the pure $X$ and pure $Z$ generators commute and have no negative relation. Thus it is a single ray. This includes path or point components. The gap is at least one.

The plane ground state is the product of these pure finite states and the unused single qubits. Every ground state must minimize on each complete finite factor since one could otherwise lower energy by operations on that factor. Uniqueness follows. The gap bound passes to the infinite ground representation by testing local vectors in finite unions of whole factors.

For a disk termination retain the induced cell complex of the disk in each rectangle and repeat the star and face prescription. Equivalently work on a lattice disk made of cells, intersect it with each closed rectangular subcomplex and keep all common cells. Edges between rectangles remain pinned. An intersection cannot have a hole, as its complement is the union of the two connected unbounded complements which meet outside a large ball. This argument allows disconnected intersections. All changes take place within bounded distance of the cut, and rounding or assigning dangling edge sites requires only pinning the unused sites. The same rank count applies component by component. Thus every disk admits a unique ground state with the same uniform gap. This does not require placing the boundary along the original grid cuts.

## 3. Exact duality and the simple sectors

The state has exact Haag duality for **any** partition into two sets of physical qubits $A,B$. In the incomplete tensor product with the chosen pure reference vectors, each finite factor $i$ has Hilbert space $H_{i,A}\otimes H_{i,B}$, possibly with an entangled reference vector. Take any bounded $X$ commuting with the $B$ algebra. Compress to the first $n$ whole factors by inserting the reference vectors in the tail. This compression still commutes with all the $B$ matrices in the first $n$ factors. Hence it is an $A$ matrix there. Extend it by identity on the tail. These operators have norm at most $\|X\|$ and converge weakly to $X$ since their matrix elements eventually agree on vectors differing from the reference in finitely many factors. This gives the nontrivial inclusion of duality. In particular the cone duality requirement is met.

Choose any vertical cut from the partition and denote its two half-planes by $L,R$, assigning pinned qubits to either side. The state factors across the cut into two pure states. The vacuum Hilbert space is $H_L\otimes H_R$ and the half-plane von Neumann algebras are full factors on their own spaces.

An irreducible representation obeying the cone selection criterion agrees up to unitary equivalence with the vacuum representation on the complement of a cone lying strictly on the right. Choose that identification. Its left action is then the vacuum action and its right action must be $I\otimes\sigma_R$ by commutation. Irreducibility makes $\sigma_R$ irreducible. Applying the selection criterion to a cone strictly on the left shows that the amplified $\sigma_R$ and vacuum right representation are equivalent. A nonzero matrix element of the intertwining unitary between left basis vectors intertwines the two unamplified irreducibles. They are therefore equivalent. The whole sector is vacuum. This is the split argument of [2] with two cones and a straight cut. The category of transportable charges, with finite sums, is $\mathrm{Vec}$ with trivial braiding, as for a site product.

## 4. Quantitative obstruction to preparation

Inside a rectangle much larger than $r$, draw a square of side $20r$ in its interior. Join the midpoints $u,v$ of the left and right sides by the upper and lower boundary arcs. Write $Z_1,Z_2$ for the two Pauli $Z$ strings. Their product is the product of enclosed face terms $B_f$, hence $Z_1$ and $Z_2$ give the same vector on the ground state. Let $X$ be the product of stars centered in the box of radius $5r$ in the maximum norm about $u$. It is supported on the edges leaving that box. It fixes the vacuum and anticommutes with each string because exactly one endpoint is inside. For large $r$ the $r$-neighborhoods $S_1,S_2$ of the strings intersect only near $u,v$, disjoint from the $r$-neighborhood $S_0$ of the loop. All three original supports have size $O(r)$.

Suppose a quasi-local automorphism $\alpha$ pulls the three observables back to a site product vector $\Omega$, with fixed product ancillas allowed at either end. Let
$$
 \eta=\alpha(Z_1)\Omega=\alpha(Z_2)\Omega,\qquad M=\alpha(X).
$$
Then $\langle\Omega,M\Omega\rangle=1$ and $\langle\eta,M\eta\rangle=-1$. Suppose each pulled-back observable has an approximation supported in its indicated neighborhood with operator-norm error at most $\delta$. Approximants can be taken to be contractions for the usual quasi-local conditional expectations. For the numerical constant below define $\delta$ using **contractive** approximants, or equivalently constrain the infimum to the unit ball.

Let $P_i$ project onto vectors equal to the input product outside $S_i$. These commute and $P_1P_2$ is the analogous projection for $S_1\cap S_2$. By the string approximations $\|(I-P_i)\eta\|\le\delta$ for $i=1,2$. Therefore
$$
 \|(I-P_1P_2)\eta\|\le\sqrt2\delta .
$$
Unless $\delta\ge1/\sqrt2$ already, normalize $P_1P_2\eta$ to $\zeta$. Its pure-state trace distance from $\eta$ is at most $\sqrt2\delta$. The loop approximant sees exactly the same reduced state in $\zeta$ and $\Omega$. Thus
$$
 2\le 2\delta+2\sqrt2\delta .
$$
The lower bound $\delta\ge 1/(1+\sqrt2)$ is uniform in $r$. In a uniform quasi-local circuit or locally generated automorphism as in the question, the localization errors on these strings tend to zero. In particular an estimate of the form $C|\mathrm{supp}|f(r)$ with $rf(r)\to0$ suffices. Uniform spectral flows of the usual rapidly local interactions have such estimates [3]. This contradiction proves inequivalence. It never uses a degenerate planar ground space or imposes any symmetry. It applies equally to a preparation in the opposite direction by inversion.

## 5. Both states can have nonzero correlation length

Add a second layer to **each** system on the vertices. In every vertical segment of a rectangle put the coherent square root of the free-end classical Ising distribution
$$
 \pi(s)\propto \exp\left(\beta\sum_j s_js_{j+1}\right),\qquad
 s_j\in\{-1,1\},\qquad 0<\tanh\beta\le 1/4 .
$$
It is the unique zero state of the Hamiltonian obtained by conjugating the negative continuous-time heat-bath generator on functions by $\operatorname{diag}(\sqrt\pi)$. Each site updates at rate one. Its conditional expectation is an orthogonal projection in $L^2(\pi)$, and the conjugated term is identity minus the projector onto the two-entry square root conditional vector controlled on the neighbors. Only nearest neighbors enter. The chain is irreducible. A one-spin disagreement is removed at rate one and creates disagreements on the two neighbors at total rate at most $2\tanh\beta$ under common uniform draws, by the conditional probability $(1+\tanh(\beta\sum s_{\rm neighbor}))/2$. Summing the same influence bounds over disagreements gives exponential contraction of mean Hamming distance at rate at least $1-2\tanh\beta$. Acting on a nonconstant eigenfunction and using its Hamming Lipschitz seminorm gives the same lower bound on the gap. This works throughout the smooth path from zero and after disk cuts by using free ends.

Thus this added layer is related to a product by uniform spectral flow [3]. Its connected $Z$ correlations within a segment are $(\tanh\beta)^\ell$ at distance $\ell$ by the classical Markov transition probabilities, at arbitrarily large separations. The factorization and duality arguments still apply. A claimed equivalence would compose with the spectral flow and its inverse to contradict §4.

The persistent localization error in §4 witnesses a distinction that the transportable cone category misses in these inhomogeneous examples. The added chains change the correlation functions while retaining the cuts and the spatial variation of the local topological data. An ergodic law over samples in §2 does not make the individual states translation invariant.

The homogeneous bulk question remains open. In particular nothing here constructs a translation-invariant counterexample, verifies the Kim–Ranard entanglement-bootstrap axioms for the patches, or contradicts classification under those axioms. The role of uniformly defined bulk anyon data beyond this transportable DHR comparison is unresolved.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

[1] Kim and Ranard, [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379). Their local entanglement hypotheses are outside the scope of this construction.

[2] Naaijkens and Ogata, [The split and approximate split property in 2D systems](https://arxiv.org/abs/2102.07707), §4 and the discussion after Remark 4.9. They explicitly warn about lack of homogeneity. The sector calculation below uses this split principle. [Ogata's category construction](https://arxiv.org/abs/2106.15741) gives background on cone-localized sectors.

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), for the spectral flow used to add nonzero correlations.

[4] Bravyi, Hastings and Verstraete, [Lieb-Robinson Bounds and the Generation of Correlations and Topological Quantum Order](https://arxiv.org/abs/quant-ph/0603121). Background on locality obstructions. The proof below uses one vacuum on a disk.
