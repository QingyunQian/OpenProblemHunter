> Illustration only. The constraints prohibit decoded logical errors by construction. This example is excluded from the answer.

# PC-4505 · B. Contacts with decaying time correlations

This second construction makes a different tradeoff from [A](proof.md). It uses local constraints on *when* an error is allowed. It has a continuum of bath frequencies, a finite-time trace-distance revival uniform in system size and an exact logical subsystem. It illustrates why specifying which transitions are compulsory matters.

## 1. The graph of allowed errors

Use the same welded Hamiltonian, units and Gibbs syndrome probabilities as in A. Join two checks if their supports share a qubit. Degree is bounded, and the nonempty syndrome $S_R$ of each single-qubit Pauli $R$ is a clique. For every such Pauli set $S=S_R$, $d=|S|$ and use
$$
 T_R=R\,{\bf1}_{s\cap N[S]=\varnothing},
$$
where $N[S]$ includes $S$ and its neighbors. Its adjoint removes $S$ when all of $S$ and none of its exterior neighbors are excited. Both operators are supported in a uniformly bounded check neighborhood. The raising piece costs energy $d$. There is no measurement of a syndrome during storage. The projectors are factors in a time-independent interaction.

Call a connected component of the excited set removable if it equals any such $S$. Choose a canonical Pauli $R_S$ for each pattern. Delete all removable components of $s$ to get $r(s)$. It is a realizable syndrome because these deletions are actual Pauli flips. Choose any Pauli $F_r$ creating each residual syndrome from the ground space. Encode the logical qubit in sector $s$ using the isometry
$$
 W_s=\left(\prod_{S\ {\rm removable\ component\ of}\ s} R_S\right) F_{r(s)} W_0
$$
with fixed product order and ground isometry $W_0$. All phases are immaterial. Use these $W_s$ for both preparation and readout in place of the identification in A. The joint preparation again tensors the thermally weighted encoded state with the free thermal reservoir.

An allowed move adds or removes a whole isolated component and cannot merge or split any other component. Thus $r$ stays fixed. If two one-qubit Paulis realize the same nonzero pattern, their product preserves the ground space and acts there as a scalar. Indeed they touch a common check so their product is supported in a bounded cube. Proposition 5.7(i)–(ii) of the [welded-code source](https://arxiv.org/pdf/2611.21749v1#page=48) puts the ground space inside the safe space and forces the compressed product to commute with the two irreducible logical Paulis. Consequently for each allowed arrow $s\to s'$,
$$ W_{s'}^\dagger R W_s=e^{i\theta(R,s)}I_2, $$
by Pauli reordering. In these coordinates every $T_R$, its adjoint and $H_S$ act only on the syndrome register. This proves exact preservation of the qubit, including entanglement, by the full evolution for any bath coupled through these arrows. In particular $F_e(t)=1$ and the lifetime is infinite. The terminal identification may be global. There is no restriction to computationally efficient state preparation or recovery in the statement.

These are active channels even in the thermal preparation. For any bounded list of checks $D$, the probability of finding them all unexcited is at least $2^{-|D|}$. Expand the projector as a product of $(I+Q_i)/2$. Every check product has nonnegative thermal expectation, by expanding the commuting Gibbs factors as positive multiples of $I+\tanh(\beta/2)Q_i$. No check product is $-I$ in a frustration-free code. The identity term gives the stated bound. Thus the gate opens with a size-independent probability. Also the pattern after creation has the corresponding Gibbs weight multiplied by $e^{-\beta d}$. This does not make the dynamics irreducible.

## 2. Bounded spin chains

Give each $R$ its own semi-infinite chain of two-level spins in its equilibrium state at the same fixed inverse temperature. The chains are independent internal reservoirs attached locally to their respective code sites. Their free Hamiltonians are
$$
 H_{B,R}=d\sum_{\ell\ge1} n_\ell+
 J\sum_{\ell\ge1}(b_\ell^\dagger b_{\ell+1}+b_{\ell+1}^\dagger b_\ell),
 \quad 0<J<1/4 .
$$
Here $b=|0\rangle\langle1|$ and $n=b^\dagger b$. Couple by
$$V_R=g_R(T_R\otimes b_1+T_R^\dagger\otimes b_1^\dagger).$$
There are no interactions between different chains. The combined graph has bounded degree and the contacts have norm $\le g_R$. The three-dimensional requirement is on the memory. Each bath has a one-dimensional internal coordinate.

For completeness, on a finite chain set $c_\ell=\prod_{j<\ell}(1-2n_j)b_\ell$. These operators anticommute at distinct sites, satisfy the canonical fermion relations and give $b_1=c_1$. The quadratic one-particle matrix has sine eigenvectors with wave numbers $u=j\pi/(m+1)$ for length $m$ and energies $E=d+2J\cos u$. Diagonalizing the independent fermionic modes gives occupation $f(E)=(1+e^{\beta E})^{-1}$. Taking Riemann sums, the infinite-chain boundary measure is
$$
 \nu_d(dE)=\frac{\sqrt{4J^2-(E-d)^2}}{2\pi J^2}\,{\bf1}_{|E-d|\le2J}\,dE.
$$
The two ordered free correlations are integrals against this measure of $(1-f(E))e^{-iEt}$ and $f(E)e^{iEt}$. Anomalous correlations vanish. Different contacts have zero connected correlations at every time. Both autocorrelations are bounded by $C_{\beta,J,w}(1+|t|)^{-3/2}$. Indeed after cutting off smooth interior terms, each edge integral has amplitude $\sqrt x$ times a smooth function of distance $x$ from an endpoint. The first interval of length $1/|t|$ contributes $O(|t|^{-3/2})$. Integrating twice by parts on the remainder gives the same bound including both boundary terms, since the second derivative is $O(x^{-3/2})$. The small-time bound is one. This specifies the correlations of the operators entering the interaction, not an assumption that every observable of a bath mixes.

The equilibrium boundary occupancy and vacancy are both strictly positive uniformly over the finite set of gaps. On an eligible syndrome the leading probability of an upward transition from this contact is $g_R^2\langle n_1\rangle t^2$, with remainder $o(t^2)$, and similarly with vacancy for a downward transition. Distinct reservoirs have no first-order amplitude cross terms in these probabilities. The density of bath modes at the system gap is nonzero.

All infinite-bath statements can be obtained at fixed memory size by taking finite-chain limits. For each fixed time, free evolution of the boundary fermion converges in norm by convergence of the one-particle propagator applied to the first basis vector (bounded tridiagonal matrix and its finite sections). The norm of the annihilation operator smeared with a vector is its one-particle norm. Finite equilibrium correlation functions converge by mode diagonalization and fermion pairing, or by expanding the finite Gibbs product over independent occupation numbers. The interaction-picture Dyson series is dominated on bounded intervals by the exponential of the sum of the contact norms times the interval length. This gives the reduced evolution at every time. Logical preservation already holds at every finite cutoff.

## 3. Certifying memory of the bath by backflow

Mark a single nonempty-syndrome contact $R_*$ with $g_*=g>0$ fixed and weak. Let $D_0$ be a size-independent upper bound on the number of other contacts whose system supports intersect that of the marked contact. Take every other $g_R=g/[1000(1+D_0)]$, and $J=g/1000$ with $g<1/4$. No coupling is reduced as size increases.

Compare to an auxiliary evolution omitting just those overlapping contacts and the **first bond** of the marked chain. Use the same initial state, including correlations between the first spin and its tail. The remaining interaction-picture terms commute with the marked one at all pairs of times because $[H_S,T_R]=dT_R$ and the supports are disjoint. The marked evolution can be applied first. Its resonant exchange on $|\psi_0\rangle,R_*|\psi_0\rangle$ for a pure ground vector $\psi_0$ is an ordinary two-level excitation swap, with the bath boundary initially diagonal. At $t_1=\pi/(2g)$ either of these system inputs leaves the same reduced spin state. All later-applied disjoint contacts see this same state and their independent baths. Correlations with the severed tail are irrelevant since that tail is traced out. At $t_2=\pi/g$ each input returns to its initial sector. A check in $S_{R_*}$ distinguishes the sectors perfectly and commutes with the disjoint contacts and free system Hamiltonian.

Thus the reference distances are zero and one. The omitted perturbation has norm $b\le 2g/1000$. By Duhamel the change in either output in trace distance is at most $bt$, hence the actual distances obey
$$ D(t_1)\le 2bt_1,\qquad D(t_2)\ge1-2bt_2. $$
The increase is strict and uniform in size. This is a physical-spin channel test using two inputs, separate from the Bell-pair storage test. The same estimates hold at every sufficiently long finite chain length and pass to the limit.

## 4. Optional exponential-contact variant

Here the *system–bath couplings* remain bounded, but we allow unbounded one-particle energies deep in a reservoir. This distinction is important. The preceding bounded-chain model needs no such extension.

For each gap $d\ge1$ let $h_d(E)$ be the normal density with mean $d$ and standard deviation $\sigma=g/10000$. Split its mass into $p_+,p_-$ on the positive and negative half-lines. Make two independent spin chains with boundary spectral measures on $x>0$ given by $h_d(x)dx/p_+$ and $h_d(-x)dx/p_-$. Use the boundary operator
$$ B=\sqrt{p_+}\,b_{+,1}+\sqrt{p_-}\,b_{-,1}^\dagger $$
in place of $b_1$, and its adjoint in the reverse term. The norm is at most $\sqrt2$. To construct each chain, orthonormalize $1,x,x^2,\ldots$ in its measure and use the tridiagonal matrix of multiplication by $x$ for the onsite and exchange coefficients. Orthogonality gives tridiagonality. Polynomials are dense even in the graph norm of multiplication: an orthogonal function for the measure weighted by $1+x^2$ would give a finite measure with all moments zero and an entire Laplace transform by the Gaussian tail, hence zero by Fourier uniqueness. Thus the finite sequences form a core. Finite sections extended by zero converge in strong resolvent sense (test their resolvents on the dense range of the operator minus $i$ on that core). This gives strong convergence of the one-particle unitaries and bounded continuous Fermi functions on fixed vectors. The same finite-chain construction and Dyson argument therefore apply.

Since $f(-x)=1-f(x)$ the boundary pairings are exactly the two integrals in §2 with $\nu_d$ replaced by $h_d(E)dE$ on the entire real line. For either sign of time shift the contour by any fixed $0<a<\pi/\beta$ in the appropriate direction. There are no Fermi poles in the strip, the Fermi factors are bounded there and the Gaussian remains integrable on the shifted line. The resulting bound is $C_{\beta,a,\sigma}e^{-a|t|}$, uniformly in size. The constants need not be small. Different contacts remain independent.

For the revival comparison retain only the marked positive boundary spin at resonance. The first Jacobi diagonal differs from $d$ by at most $\sigma/\sqrt{p_+}$ and the first hopping is the conditional standard deviation, also at most this value. Moreover $\sqrt{p_-}\le\sigma/d$ by the second-moment bound and $p_+\ge1/2$. Cutting the first positive bond, restoring its field to $d$, replacing $B$ by $b_{+,1}$ at the marked contact, and removing overlapping contacts altogether costs at most
$$
 2\sqrt2\,\sigma + 2g\sigma/d + \sqrt2\,g/1000 < g/100 .
$$
We used the off-diagonal block norm of the marked exchange and $1-\sqrt{p_+}\le\sqrt{p_-}$. The reference initial state is again unchanged. The estimates of §3 still give strict backflow. The logical factorization of §1 is unchanged.

These examples leave open protection with simultaneously generic unconstrained errors and rapidly mixing baths. The statement asks us to choose the microscopic model.
