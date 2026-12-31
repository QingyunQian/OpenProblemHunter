# PC-2046 · A local circuit test for a symmetric gapped termination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Criterion for an anomalous boundary of an interacting crystalline SPT phase](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

**Full solution**

Cut a symmetry-forgetting preparation of the bulk to the actual sample. In that frame test whether the induced symmetry admits a circuit taking the product vacuum to an invariant ray with rapidly vanishing single-site defects into the interior. This is necessary and sufficient in the short-range-entangled circuit formulation. The proof constructs boundary interactions with a uniform gap, including for approximate bulk agreement. Interior fixed-point charges are allowed.

This is a phase-level criterion for short-range entanglement defined by uniform local preparation without the protecting symmetry. It allows rapidly decaying interactions and gives finite-range parents for exact bounded-depth data with exact collar agreement. It is a variational criterion, not a promise of a terminating algorithm on arbitrary microscopic inputs or a theorem that all invertible phases obey a given generalized-homology classification.

## 1. Two forms of the criterion

In a description by equivariant generalized homology the appropriate test is known [2]. For sample $X$, boundary $Y$ and the actually preserved spatial group $H$, take the relative bulk class $x\in h_0^H(X,Y)$. The obstruction is
$$
 \partial x\in h_{-1}^H(Y).
$$
It vanishes exactly when $x$ lifts to $h_0^H(X)$ by the exact sequence of the pair. The boundary here includes the lower-dimensional strata, so solving independent face problems does not suffice. A decoration supported entirely on an interior fixed point comes from an absolute class. This explains why the restriction of the abstract bulk symmetry class to $H$ alone is the wrong test [1].

I give a second version which does not require a classification by generalized homology. It is a circuit feasibility test with a constructive gap estimate. No Hamiltonian, gap or unknown excitation spectrum on the boundary is an input to the test. The part requiring care is that local errors small deep inside can occur on arbitrarily many sites. Summing their norms would not give a uniform gap.

Use the microscopic phase convention in which a short-range-entangled (SRE) state is preparable from a product after forgetting the protecting symmetry by a uniformly local circuit or finite-time locally generated evolution. Include product ancillas as usual, with any allowed symmetry representations specified. Locality includes faster-than-any-power tails, as in spectral flow [3]. All bounds are uniform on the sample family. Write $f(r)$ for a nonnegative bound $O_p((1+r)^{-p})$ for every $p$, allowed to change from line to line. Lattices have bounded site dimension and polynomial ball growth. A bulk representative of the SPT phase is a symmetric state $\omega$ with such an unconstrained preparation $U$. This is the symmetry-forgetting SRE hypothesis on the bulk. For fermionic tensor factors use even operations, retaining fermion parity, with a product of local parity eigenvectors. The estimates use even projections. The assertion concerns local boundary conditions for a phase, so a symmetric parent representative may be chosen. A problem fixing every term of some supplied non-frustration-free Hamiltonian would be more restrictive.

For the samples $\Lambda$ with their actual faces, corners and action $u_\Lambda(h)$, cut the preparation to the sample, obtaining $U_\Lambda$. Dropping interactions beyond the cut changes the action on a unit local operator a distance $r$ away by at most $f(r)$ [3]. Denote the product vector by $o$, the single-site defect by $p_j=I-|o_j\rangle\langle o_j|$, and the distance of $j$ to the exterior by $d_j$. Form the known operators
$$
 C_\Lambda(h)=U_\Lambda^\dagger u_\Lambda(h) U_\Lambda.
$$

**Test.** Search over uniformly local SRE preparation circuits $V_\Lambda$, without a symmetry constraint on the gates. The conditions are
$$
 \left|\langle o|V_\Lambda^\dagger C_\Lambda(h)V_\Lambda|o\rangle\right|=1
 \quad(h\in H),\qquad
 \sup_{\Lambda,j}(1+d_j)^p
      \langle o|V_\Lambda^\dagger p_j V_\Lambda|o\rangle<\infty
 \quad(p=1,2,\ldots). \tag{1}
$$
The same family has to pass all powers. A symmetric gapped SRE termination exists exactly when this test passes. It tests rays, so a symmetry character is allowed. The second test needs only one-site probabilities in the cut preparation frame. Circuits may act everywhere, which avoids assuming that a preparation with trivial bulk output can always be compressed to a thin boundary circuit. The test is variational and need not be efficient.

## 2. Necessity and independence of the representative

An SRE termination agreeing with the bulk state on deep interior probes has a uniform preparation $W_\Lambda$. Set $V_\Lambda=U_\Lambda^\dagger W_\Lambda$. The first test follows from symmetry. To see the second, test the deep interior by $U_\Lambda p_j U_\Lambda^\dagger$, truncating to a ball of radius $d_j/3$ with error $f(d_j)$. Its bulk expectation is zero up to the cut error. Here bulk agreement means errors $f(d_j)$ on such norm-one probes, equivalently allowing any fixed polynomial factor in the ball radius. Section 5 proves this property for arbitrary boundary terms on the canonical positive bulk representative.

Conversely the one-site test implies this full local agreement. For $\phi=V_\Lambda o$, the probability of any defect on a set $S$ is at most $\sum_{j\in S}\langle p_j\rangle_\phi$. The trace distance of its reduction from the product there is at most the square root of that sum. Apply the cut preparation, using a slightly larger ball still in the deep interior. All polynomial volume losses preserve rapid decay. This also proves independence of the choice of $U$. Applying a symmetry-preserving bulk circuit cut equivariantly to the sample transports a passing family to one for the new representative. One can cut a symmetric generator by retaining whole symmetry orbits of terms inside the sample. The same argument applies to the inverse. Thus the test depends on the phase and geometry, with the same stable degrees of freedom allowed on both sides.

## 3. Two estimates about a product

In the following calculations work in the $U_\Lambda$ frame. Call an operator family $D_i$ centered at $i$ if it is uniformly bounded with approximants on the radius-$r$ ball of error $f(r)$. Conjugation by a uniform local preparation preserves this property by first truncating to half the radius. Write $E_{i,r}$ for the product-vector expectation outside the ball, extended by the identity. It fixes operators on the ball and is contractive, so its approximation error is at most twice the best local error. Use the shell differences $D_{i,r}=E_{i,r}(D_i)-E_{i,r-1}(D_i)$ starting with $E_{i,-1}=0$. On $o$ these differences give orthogonal increments of the projection of $D_i o$ onto the subspaces with product exterior. This gives two facts.

**Correction.** If $\|D_i o\|\le f(d_i)$ there is a centered $Y_i$ with $Y_io=D_io$ and $\|Y_i\|\le f(d_i)$. For each shell take the rank-one map from the product on the ball to $D_{i,r}o$ on that ball and extend by identity. Sum these maps. The norms are at most both $\|D_io\|$ and $f(r)$. The geometric mean of the two bounds is summable over $r$ and remains rapidly small in $d_i$. The construction preserves even parity for even inputs.

**Factorization.** If $D_io=0$ then
$$
 D_i=\sum_j W_{ij}p_j,\qquad
 \|W_{ij}\|\le f(\operatorname{dist}(i,j)). \tag{2}
$$
Indeed each shell kills the product so it can be right-multiplied by $1-\prod_{j\in B(i,r)}(1-p_j)$. Telescope this expression as $\sum_j[\prod_{k<j}(1-p_k)]p_j$ within the ball. Its coefficients have norm at most one. Summing shells gives (2) with the row localized at $i$. If also $\|D_i\|\le f(d_i)$ the coefficient bound can be taken to be $f(d_i)f(\operatorname{dist}(i,j))$ by the same geometric-mean argument. Such matrices of operator coefficients are bounded on the Hilbert direct sum over sites by the ordinary row and column sum test applied to their norms. In the last case their restriction to rows $d_i>w$ has norm tending to zero uniformly with $w$. All these assertions use polynomial ball growth.

## 4. Constructing the gapped boundary from a passing circuit

Suppress sample indices and put $A_i=V p_i V^\dagger$. These are commuting projectors with $\sum A_i\ge I-|\phi\rangle\langle\phi|$. By (1), $\|V^\dagger p_i V o\|\le f(d_i)$. Apply the correction to $V^\dagger p_i V$ and set
$$
 B_i=p_i-VY_iV^\dagger .
$$
Then $B_i\phi=0$ and $B_i-p_i$ is centered and rapidly small in $d_i$. Operators $B_i$ need not be projections.

We also have $\|A_i o\|\le f(d_i)$. Indeed $A_i$ annihilates $\phi$, and the reduction of $\phi$ on the ball of radius $d_i/3$ agrees rapidly with the product by §2. Truncate $A_i$ there to compare the two expectations and use $A_i^2=A_i$. Correct $A_i$ on $o$ and use (2) on the corrected operator. This writes
$$
 A_i=\sum_j W_{ij} B_j + D_i ,
 \qquad D_i\phi=0,\qquad \|D_i\|\le f(d_i). \tag{3}
$$
Here $D_i$ is the correction plus $\sum_j W_{ij}(p_j-B_j)$. It is centered. To check the bounds, split the sum at $\operatorname{dist}(i,j)=d_i/2$. The near part uses $d_j\ge d_i/2$, the far part uses the row tail in (2). For localization at radius $r$ discard shells bigger than $r/2$ in that construction and truncate the remaining $p_j-B_j$ to radius $r/2$ about $j$.

Conjugate $D_i$ by $V^\dagger$ and use (2) again, now with the extra $f(d_i)$ bound. Conjugating back gives $D_i=\sum_j L_{ij}A_j$. For some fixed $w$, the rows $d_i>w$ of $L$ have norm at most $1/2$ on the direct sum. Thus for every vector $\psi$, using the direct-sum norm for lists of vectors,
$$
 \|(A_i\psi)_i\|
 \le \|(A_i\psi)_{d_i\le w}\|
      +\|W\|\|(B_i\psi)_i\|+\tfrac12\|(A_i\psi)_i\|.
$$
Consequently
$$
 K=\sum_i B_i^\dagger B_i+\sum_{d_i\le w} A_i
 \ \ge\ \frac{I-|\phi\rangle\langle\phi|}{4(1+\|W\|^2)} .
$$
This is the uniform gap estimate. The state is annihilated exactly. The difference from $\sum_i p_i$ consists of local boundary interactions, including rapidly decaying tails into the bulk. For example the shell expansion of $B_i^\dagger B_i-p_i$ has bounds $f(d_i)f(r)$ by interpolation as in §3.

Return to the physical frame and average $U_\Lambda K U_\Lambda^\dagger$ over the actual symmetry of the sample. Every conjugate annihilates the same ray by (1) and satisfies the same lower bound. Hence the symmetric result has a unique gapped SRE ground state. Its bulk is the symmetrized product parent $\sum_i U p_iU^\dagger$ averaged under the symmetry, since cuts and all corrections are rapidly localized at the boundary. The bulk parent represents the given symmetric state, with a gap by the same projector inequality. In the exact finite-depth case with exact agreement beyond a fixed collar, the shell corrections vanish identically there and the construction gives finite-range terms.

## 5. Full bulk space group and arbitrary boundary terms

Here are details avoiding two possible restrictions of the argument. One may keep the *entire* bulk space group in choosing the parent, and the physical boundary terms in the necessity direction need not be positive or frustration free.

In the infinite product frame let $\alpha_g$ be the bulk symmetry conjugated by $U$, preserving the product state. Set
$$
 q_{jg}=\alpha_g(p_{g^{-1}j}),\qquad Q_j=\operatorname{av}_g q_{jg}.
$$
These are positive centered contractions annihilating the product, uniformly in $g$. Spatial symmetries move sites isometrically with on-site actions. For an infinite space group take a common pointwise norm subsequential limit of averages over a left Følner sequence, possible by uniform local approximability and countability of sites. A space group is virtually abelian. By left invariance the family $Q_j$ is covariant under $\alpha$. Infinite sums below are interaction or quadratic-form statements. All identities on centered operators are norm limits of local ones.

The reverse factorization
$$
 p_i=\sum_j W^{g}_{ij} q_{jg},\quad
 \|W^{g}_{ij}\|\le f(\operatorname{dist}(i,j))
$$
follows by applying (2) to $\alpha_g^{-1}(p_i)$, centered at $g^{-1}i$ and killing the vacuum, then transforming back. The row localization is uniform by locality of $U$. By weighted Cauchy–Schwarz and averaging we get the local operator inequalities
$$
 p_i\le \sum_j f(\operatorname{dist}(i,j)) Q_j,\qquad
 Q_i\le \sum_j f(\operatorname{dist}(i,j)) p_j. \tag{4}
$$
For the second direction apply (2) to $q_{ig}$ before averaging. In particular the full symmetric parent has a uniform bulk gap in the product representation by summing the first inequality.

Compress each $q_{jg}$ and $Q_j$ to the sample by taking the product expectation outside. Use bars for these compressions. An operator centered at $i$ changes by $f(d_i)$ under compression, with the compressed operator extended back by identity. For a passing circuit we can carry out §4 with bulk terms $\overline{Q}_j$. For each $g$ use $B_{jg}=\overline q_{jg}-VY_{jg}V^\dagger$ with the same correction procedure, since $\|\overline q_{jg}\phi\|\le f(d_j)$ by §2. In (3) first write the corrected $A_i$ as a row times $p_j$, then use the reverse factorization above and replace every $q_{jg}$ by $B_{jg}$, dropping exterior columns. The substitution error is centered and $f(d_i)$ by the same near/far splitting as in (3). More explicitly, do these substitutions on the infinite lattice with the finite operators extended by identity, then compress the resulting equation. A factor $B_{jg}$ on the right passes through compression. Products of rows retain rapid decay by convolution. The residual kills $\phi$ exactly. The rest of the gap proof is unchanged with constants uniform in $g$. Moreover $B_{jg}^\dagger B_{jg}-\overline q_{jg}$ is centered and $f(d_j)$ since $q_{jg}^2=q_{jg}$ before compression. Average the resulting positive parents along the same subsequence, refining for convergence on finite samples as needed. Conjugate back and average over $H$ as in §4. The resulting bulk parent in the physical frame is $U(\sum_j Q_j)U^\dagger$.

Conversely any local termination of this canonical parent in the cut frame has the form
$$
 \sum_{i\in\Lambda}\overline Q_i +\sum_i b_i
$$
where $b_i$ are centered with $\|b_i\|\le f(d_i)$. This covers bounded local terms at the boundary and rapidly decaying boundary modifications. The change of frame and alternative local cut conventions only add errors of this type by the cut estimate. In a ground state $\sigma$ set $e_j=\sigma(p_j)$ and $E(S)=\sum_{j\in S} e_j$. Compressing (4) preserves both inequalities with all exterior $p_j$ replaced by zero. In the first inequality the omitted exterior $Q_j$ contribute at most $f(d_i)$ per interior $i$.

Fix $x$ of depth $D$, choose $R\le D/2$ and reset $S=B(x,t)$ to the product there, keeping the exterior reduction, for $R/2\le t\le 3R/4$. Denote the resulting state by $\sigma'$. The energy cannot decrease. Inside $S$ the terms would lose all their expectations if supported there. For each $i\in S$ apply this first to the vacuum compression of $\overline Q_i$ to the largest centered ball inside $S$. For $i\notin S$ use the largest ball disjoint from $S$, where the expectation is unchanged. All remaining shell differences are Hermitian, kill the product on their ball, and have norms at most $f(r)$ for radius $r$. Their absolute expectations in either state are therefore at most
$$
 f(r)\sum_{j\in B(i,r)}e_j ,
$$
since the projection away from the local product is at most the sum of the defect projections and reset never increases those probabilities. Such shells have $|\operatorname{dist}(x,i)-t|\le r+1$. Summing over centers and radii costs only polynomial factors and yields
$$
 \sum_{i\in S}\sigma(\overline Q_i)
 \le C\sum_j f(|\operatorname{dist}(x,j)-t|) e_j + f(D). \tag{5}
$$
The last error comes from the $b_i$. For centers within $D/2$ of $x$ use their rapid smallness in depth, and for the rest sum their localization tails to $S$, at least a fixed fraction of the distance to $x$. This estimate is independent of total sample area.

Average (5) over integer radii in the stated interval. For each $j$ the sum of weights is bounded, and $j$ outside $B(x,R)$ have rapidly small total contribution. Apply compressed (4) for $i\in B(x,R/4)$, summing over $i$. The columns outside $S$ are at least $R/4$ away and the interior column sums are bounded. This gives
$$
 E(B(x,R/4))\le C R^{-1} E(B(x,R))+ f(R).
$$
Start at $R=D/2$ with the trivial polynomial volume bound and iterate any fixed number of times, losing a factor of four in radius each time. This proves $e_x\le f(D)$ for arbitrary ground states, as required. No stability assumption on the edge was needed for this interior estimate.

## 6. Reading the test

For a fixed-point product decoration on which symmetry acts by a character, with trivial exterior vacuum, $V=I$ passes. The same holds for a local cluster carrying the character if $U$ prepares that cluster inside the sample. A two-spin singlet on a reflection-exchanged pair at the center of an otherwise polarized sample illustrates a minus sign in (1). Product-projector parents dressed on that pair give a gap of one. A requirement of literal vector invariance would discard such representatives. At the other extreme, failure of (1) for every uniformly local family excludes any simultaneous realization of symmetry, a unique uniform gap and SRE in this phase convention. The test makes no assertion about which alternative is energetically preferred.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

[1] Thorngren and Else, [Gauging Spatial Symmetries and the Classification of Topological Crystalline Phases](https://arxiv.org/abs/1612.00846), §IX, on the boundary question and the fixed-point obstruction to an overly simple criterion.

[2] Shiozaki, Xiong and Gomi, [Generalized homology and Atiyah-Hirzebruch spectral sequence in crystalline symmetry protected topological phenomena](https://arxiv.org/abs/1810.00801), §3.1.1. Their connecting homomorphism already gives the criterion within generalized homology. See also [Crystalline Equivalence Principle for Anomalies](https://arxiv.org/abs/2611.15857).

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), especially §5. This supplies the locality and restriction estimates for ordinary smooth gapped spectral flows.
