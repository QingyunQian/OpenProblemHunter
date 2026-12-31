# PC-7234 · Tail measurements from bounded-energy probes and a locality distinction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A microscopic excitation-detector principle for gapped bosonic phases](https://openrsi.foundation/openrsi-physics/commons/p/PC-007234/)

**Full solution**

For the usual norm-closed local algebra, a bounded double sequence of exterior measurements suffices to separate every pair of inequivalent pure excitations. The detector quotient is defined using energy-transfer tests on arbitrary states before taking sectors. The reverse implication follows by pure-state decomposition. With exact finite-support conversion the proposed universal principle is false even for a gapped product chain, as an explicit one-particle state shows.

The proof uses iterated strong limits, with no complexity or uniform annulus-width bound. It establishes a microscopic operational version and distinguishes it from homological equivalence of formal strings. It does not assert that every formal braiding theory occurs in a Hamiltonian.

## 1. Locality and the answer

There are two mathematically distinct readings of “a local operator converts one into the other.” The distinction matters even for one particle of energy exactly one.

* For the **norm closure of finite-site operations**, the standard superselection convention [3], I give an affirmative result for a microscopic definition by exterior operator limits. Both implications hold. The proof constructs the test for any chosen pure state without knowing the other sectors.
* For **exact bounded support**, the statement as written admits a counterexample in §6, for any bounded operational detector at infinity. This is why a specification of locality is essential.

The notion below measures the charge seen at infinity. It allows postprocessing of readings and iterated limits. It does not measure the cost of implementing a test or classify paths of string operators up to deformation. In particular an identity of readings makes no assertion that a formal chain in a proposed abstract theory is a boundary.

## 2. Define detectors without using a list of sectors

For the operational statement, the lattice is countable with finite-dimensional local spins and norm-continuous dynamics on each observable. Use the microscopic spin algebra $\mathcal A$, the norm closure of the finite matrix algebras on finite subsets. For an actual boundary use the microscopic system with its bulk, in half-space geometry. Take balls intersected with that geometry. This permits dressing operators into the material. The exterior of any ball is still a tensor complement. In the boundary case the hypothesis of no bulk fractional excitations is what permits interpreting the fractional excitations of this system as boundary charges. The argument needs no stand-alone tensor factorization of an effective surface Hilbert space.

Write $\alpha_t$ for physical Heisenberg time evolution. Use the frequency sign for which $e^{it\nu}$ has transfer $\nu$. By a bounded-energy probe state of cutoff $m\in\mathbb N$ mean **any** state $\rho$, including a mixed state, satisfying
$$
 \rho(B^*B)=0 \quad\text{whenever}\quad
 \operatorname{sp}_\alpha(B)\ \text{is compact in }(-\infty,-m). \tag{1}
$$
Here the spectrum is the Fourier support of $t\mapsto\alpha_t(B)$, tested by all bounded linear functionals. One can filter microscopic operators by integration against smooth rapidly decreasing time kernels [4]. This test uses only dynamics. It says the state cannot supply a transfer below $-m$. The vacuum passes it. Let $\Pi$ be the direct sum of the cyclic representations of all states passing (1) for some finite cutoff. No equivalence, fusion data, braiding or chosen charged state enters $\Pi$.

Let $F_R$ be the local algebra of the radius-$R$ ball. A measuring procedure consists of uniformly bounded finite-site operators $D_{R,k}$ supported **outside** that ball, such that
$$
 D=\mathop{\mathrm{s^*\!-\!lim}}_{R\to\infty}
 \mathop{\mathrm{s^*\!-\!lim}}_{k\to\infty}\Pi(D_{R,k}) \tag{2}
$$
exists, where both operators and adjoints converge strongly. A single sequence is allowed as a constant inner sequence. The inner limit at fixed exclusion radius permits arbitrary precision and range in its exterior. Two procedures agree if these operators on the test Hilbert space agree. A constant scalar reading is trivial. Real and imaginary parts give ordinary bounded observables. Effects may be used for yes/no tests. Local commutation and density imply $D\in\Pi(\mathcal A)''\cap\Pi(\mathcal A)'$. Thus on each pure probe it reads a scalar. A response means a scalar different from the vacuum reading.

For precision, take individual excitations to be pure states in positive-energy irreducible representations. The representation normalizes the lower energy edge to zero. Bounded-energy vectors suffice to label the classes, and ordinary finite-mean-energy wave packets can be used as well. We explain why (1) indeed tests the required representations. The norm-local conversion of a pure vector by an element of $\mathcal A$ gives a vector in the same irreducible representation, hence an equivalent cyclic representation. Conversely any two unit vectors there are related by a unitary in $\mathcal A$ by Kadison transitivity [3]. Such a unitary can be approximated in norm by local ones by finite-site approximation and polar decomposition. Thus the scalar reading is independent of the representative.

### Energy check

An irreducible positive-energy representation contains nonzero bounded-energy vectors. A unit vector below cutoff $m$ passes (1) by spectral transfer, and is cyclic by irreducibility. Conversely in the cyclic representation $(\pi,\mathcal H,\Omega)$ of a state passing (1), let $P_s$ project onto the closed span of $\pi(B)\Omega$ for compact transfers contained in $(-\infty,s)$. This increasing family vanishes below $-m$ and exhausts the space by smooth frequency cutoffs converging to the identity on every observable. Its right-continuous version gives a spectral resolution with generator $K\ge-m$.

Here is a verification that $e^{itK}$ implements $\alpha_t$. For $B$ of transfer in $[a,b]$, multiplication adds frequency supports, so $\pi(B)P_s\mathcal H\subseteq P_{s+b}\mathcal H$. The adjoint gives the other side. Passing to right limits shows that $\pi(B)$ moves a spectral interval $[u,v]$ into $[u+a,v+b]$. The same holds for every $\alpha_t(B)$. Consequently
$$
 t\mapsto e^{-itK}\pi(\alpha_t(B))e^{itK}
$$
has weak frequency support in $[a-b,b-a]$. Indeed, between vectors of compact $K$ spectrum, partition both spectral ranges into intervals of mesh $\delta$ and replace their exponentials by those of interval representatives. Nonvanishing blocks shift the original frequencies by numbers in $[-b-2\delta,-a+2\delta]$. The matrix elements converge on compact times with a uniform bound, hence distributionally as $\delta\to0$. For a compact transfer of arbitrary width use a smooth partition of unity on frequency space to decompose $B$ as a finite sum with arbitrarily narrow transfers. The displayed function therefore has support in frequency zero and is bounded, so is constant. Norm density gives implementation on the whole algebra. This calculation also shows that $\Omega$ has energies at most zero before shifting $K$, by using $B=1$ in the definition of $P_s$.

## 3. Construct a charge test at infinity

Fix a pure probe $\omega$ with cyclic vector $\xi$. Its closed left ideal $N=\{a:\omega(a^*a)=0\}$ has separable unit ball. Choose a dense sequence $a_j$ there and set
$$
 H_\omega=\sum_{j\ge1}2^{-j}a_j^*a_j,\qquad e_k=(1-H_\omega)^k .
$$
These are contractions. In every representation $\pi$, $\pi(e_k)$ converges strongly to the projection $p_\pi$ onto the common kernel of $\pi(N)$. In an irreducible representation that kernel is zero unless the representation is equivalent to $\pi_\omega$, in which case it is the line of $\xi$ transported there. Indeed a vector $\eta$ in the kernel defines the intertwiner
$$
 \pi_\omega(a)\xi\longmapsto\pi(a)\eta .
$$
It is well defined and bounded by $\|\eta\|$, since for a nonzero left-hand vector one can represent it using its norm times a unitary by transitivity. Apply Schur's lemma. This argument supplies the pure-state projection directly.

To send the support to infinity first depolarize on the ball. Let $E_R$ be averaging over a finite Weyl unitary basis in $F_R$, acting by conjugation. This is the normalized partial trace on the ball tensored with its identity. In $\pi_\omega$ the positive operator $E_R(p_{\pi_\omega})$ is finite rank with range
$$
 \operatorname{span}\{\pi_\omega(a)\xi:a\in F_R\}.
$$
Here and below $E_R$ on represented operators uses the same finite average. The range statement follows by summing rank-one positive terms. The least strictly positive eigenvalue $\lambda_R$ is the least nonzero eigenvalue of the ball density matrix divided by its Hilbert dimension, by Schmidt decomposition. Put $f_R(x)=\min(1,x/\lambda_R)$ on $[0,1]$.

Choose positive finite-site contractions $b_k$ with $\|b_k-e_k\|\le1/k$, possible by local approximation. Our procedure is
$$
 D_{R,k}=f_R(E_R(b_k)).
$$
This is a positive contraction with the required exterior support. For fixed $R$, bounded strong functional calculus gives the inner limit. In any representation the range of $E_R(p_\pi)$ is supported on the copies of $\pi_\omega$ there. To see the exact structure, let $\mathcal K$ be the closed sum of the images of the intertwiners just constructed. It is reducing, and is a direct sum of copies of $\pi_\omega$ by taking a maximal orthogonal family of them. Its complement has zero kernel projection, since any remaining intertwiner could be projected to that complement. In each copy the kernel is precisely the single line computed above. Thus the inner limit is the projection onto the span of the ball operations on these lines, and zero on the complement. As $R$ increases these projections increase to the projection onto $\mathcal K$. This proves existence in (2), including in all mixed probes.

The resulting measurement reads one on $\omega$ and zero on every inequivalent pure excitation. Taking $\omega$ to be the vacuum suffices for the first implication. The two limits have a purpose. The least nonzero eigenvalue can be extremely small, and there is no uniform estimate that allows diagonalizing the limits simultaneously over uncountably many states.

## 4. A nonconstant test must respond to a pure charge

Suppose that a detector has the vacuum reading $c$ on all pure excitations. Fix any probe $\rho$ satisfying (1). The state space is compact metrizable in its weak-star topology. By Choquet decomposition $\rho$ is a barycenter of pure states. For each operator in (1) the nonnegative integrand vanishes almost everywhere. Use a countable norm-dense subset of that transfer class, possible by separability, to impose all tests on the same full-measure set. Almost every pure component therefore satisfies (1) and belongs to a positive-energy representation by §2.

For any $a\in\mathcal A$, apply the two limits successively to
$$
 \rho\big(a^*(D_{R,k}-c)^*(D_{R,k}-c)a\big).
$$
Each is an integral of the corresponding pure-state expression with common bound $(\sup\|D_{R,k}\|+|c|)^2\|a\|^2$. Dominated convergence twice gives zero. Cyclicity gives $D=cI$ on the probe space. This proves the reverse implication. It was important to impose the energy test before forming the detector quotient, and to use ordinary limits compatible with barycenters. No perfect-pairing postulate was used.

## 5. Comparison with the geometric readings

The comparison is at the level of the detector **algebra**. Products, linear combinations and bounded limits of elementary readings implement classical postprocessing. This qualification is essential even in the toric code, since a projector on vacuum charge is a sum of loops.

In an ordinary two-dimensional topological order described by a unitary modular tensor category with its full set of simple charges, the loop taking $a$ around $b$ and returning to vacuum has normalized amplitude $S_{ab}S_{00}/(S_{0a}S_{0b})$. This is the Hopf link divided by the separate loop amplitudes. It is an exterior measurement. In the nonabelian case one may use a controlled interferometer and its vacuum-return matrix element, rather than demand a unitary phase on each enclosed charge. If an interferometric amplitude is given as a weak limit, one can realize the same scalar by strong limits on all sectors as follows. With finitely or countably many charges, choose one separable cyclic representation per charge. Bounded weak convergence there gives convex combinations in successive tails converging strongly with their adjoints by convexity on each finite list of vectors and diagonalization over a dense set. Use the pure-component argument of §4 for mixed probes. The matrix of normalized amplitudes is invertible by modularity, so every detector is equivalent to a linear combination of these loops. The reading of the vacuum projection of §3 is precisely the corresponding linear combination selecting the vacuum column.

For the parallel-planon setting of [1], let $S$ be the discrete abelian group of finite charges and $b$ the braiding pairing. A finite planon array $y$ reads $\exp(2\pi i b(x,y))$ on $x$, by loops in the mobility planes. A transversely infinite array is read by truncating it, with locally finite transverse support, and sending the in-plane loop radii to infinity. For each fixed finite charge the phase stabilizes by braiding locality. This is the extended pairing of [1, §6]. Equivalently one can diagonalize truncation and radii on the countable list of charges by the preceding argument. Infinite arrays differing by the infinite-support relations of [1] have the same reading. Conversely for the physically perfect theories of [1, Theorem 8.1], distinct array classes have different readings by that theorem.

For completeness, the elementary finite strings generate the whole measurement algebra after bounded limits. For a finite list of charges, pick one finite planon separating each pair, possible by planon modularity. The tuple of phases is injective on that list. Joint finite Fourier projections onto the phase tuples, available because the fusion exponent is finite, implement any prescribed bounded function on the list with value zero on unassigned tuples. Exhaust the countable charge set. The resulting scalar functions are uniformly bounded by the prescribed supremum. They are realized in (2) by choosing measurements successively accurate on growing finite sets of vectors. In detail, first realize each finite tuple as limiting scalar operators. Clip real and imaginary parts of a polynomial in the measured operators to their target bounds by continuous functional calculus. This preserves convergence and supplies a common operator bound before diagonalizing. This gives the claimed reduction to planon strings and their processing. No part of §§2–4 assumes that some specific set of geometric probes is complete. In particular, the operational quotient would identify an invisible formal string in a proposed nonperfect abstract pairing. It does not replace the separate compactification test of physical realizability in [1].

## 6. Exact finite support changes the answer

Take the product chain $H=\sum_{j\in\mathbb Z}|1\rangle\langle1|_j$ with unique zero vacuum and gap one. In its vacuum Hilbert space write $|j\rangle$ for the single flip at site $j$. Let
$$
 \psi=\sqrt3\sum_{j\ge1}2^{-j}|j\rangle .
$$
This is a normalized exact energy-one eigenvector. No operator of finite support applied to the vacuum gives it, since every site beyond that support would remain unoccupied. It is therefore nontrivial if exact reversible finite-site conversion is required. Nevertheless on the exterior of $[-R,R]$ its restriction has trace distance $4^{-R}$ from vacuum. Indeed the probability that the single flip is outside is $4^{-R}$, and the two inside branches are orthogonal. Hence **every** bounded exterior measurement has the vacuum reading in the limit, including (2).

If one wishes to exclude even a one-way local postselection to the vacuum, take instead the product state with local factors $\sqrt{1-4^{-j}}|0\rangle+2^{-j}|1\rangle$ for $j\ge1$ and vacuum elsewhere. It is an ordinary pure excitation of finite mean energy $1/3$. Neither direction is possible by a finite operation since the far factors are unchanged even after postselection. Its exterior trace distance to vacuum is bounded by $(\sum_{j>R}4^{-j})^{1/2}$. Both examples are trivial in the norm-closed convention as they must be. A relation allowing arbitrary one-way postselections without reversibility need not even be symmetric.

Thus the operational principle has a complete two-sided proof for the conventional sectors, while the stricter literal finite-support version fails. Requiring uniformly thin loops in unclassified systems, or distinguishing different invisible formal processes without reference to their operational limits, would be stronger requirements.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007234/)

[1] Wickenden, Shirley, Beaudry and Hermele, [Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders](https://arxiv.org/abs/2506.21773), §§6–8, especially Theorem 8.1.

[2] [Algebraic theory of abelian fractons and beyond](https://arxiv.org/abs/2610.40596), §8. This preprint discusses Pauli and fusion-complex constructions and distinguishes the physical question from the algebraic pairing.

[3] [Continuous Dependence on the Initial Data in the Kadison Transitivity Theorem and GNS Construction](https://arxiv.org/abs/2112.13315), §1 on unitary equivalence of pure states and sectors.

[4] [Lieb-Robinson bounds, Arveson spectrum and Haag-Ruelle scattering theory for gapped quantum spin systems](https://arxiv.org/abs/1412.2970), on the use of energy transfer for spin systems. Only elementary frequency support rules are needed below.
