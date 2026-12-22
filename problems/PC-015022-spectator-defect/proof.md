# A conditional spectator-defect bound for classical mediation

Conditional theorem assuming identified commuting gauge-invariant full matrix algebras, a complete classical interface and a completely positive elementary advance for each incoming history.

## Revision and scope

### Accuracy required in a refinement

Let $p$ be the success probability and $s$ the conditional positive witness excess with the unit norm convention below. For $n$ advances, put $D_n=\sum_j\delta_j$ with defects bounded uniformly over incoming histories. Cauchy–Schwarz in the telescoping bound gives
$$p s\le 2\sqrt{2nD_n}+2D_n.$$
For a uniform bound $d$ it suffices for exclusion of a measured signal to certify
$$d<\tfrac12(\sqrt{1+p s/n}-1)^2.$$
Indeed solve $2x+x^2=p s/n$ for $x=\sqrt{2d}$. A defect of order step size alone need not suffice. At fixed duration the present estimate vanishes for $d=o(n^{-2})$. This is a sufficient accuracy requirement for this estimate, with no claim of necessity for the physical process. Gauge constraints, state-dependent dressings and unobserved quantum memory may invalidate the assumptions before any numerical bound is applied. We have not established such accuracy or exact nondisturbance in a constrained gravity model.

Qingyun Qian and Huai-Ming Yu

## Observable hypotheses

Use finite laboratory registers, including local memories and the final path or spin readouts. In an interaction picture tie their matrix units to local rods, proper times and recombination controls. The two algebras A and B must be operationally independent commuting full matrix algebras of physical observables. In particular one must be able to measure coherences, not just the two diagonal path projectors. Matrix units are required to be gauge invariant on the physical space. This condition may fail for an attempted strictly localized gravitational dressing.

Here are sufficient hypotheses for the certification. They apply to deterministic or stochastic records, arbitrary two-way communication respecting causal order, and arbitrary classical memory.

1. The classical alternative has a complete classical interface. Conditional on all classical boundary and history labels, all quantum information available to subsequent dynamics is in A and B, including any local ancillas. No additional shared quantum resource is available. The initial conditional state is separable. Distinguishable species exclude exchange of a common matter excitation, but do not on their own prove this completeness assumption.
2. Physical surface evolution is linear, normalized and completely positive, also for arbitrary spectator references. It admits a sequence of advances across small spacetime patches touching at most one tube, or a limit of such evolutions in output trace norm. Keep the rest of the surface fixed during an advance. In the interaction picture used here local free transports are removed. A spectator in the unchanged spacelike part has the same expectation for every physical input after averaging over all new classical records. Test this separately for each incoming classical history. Propagating records can later reach the other tube only in its causal future.
3. Matrix units for the unchanged register can be identified across those output sectors reachable in one advance. Classical constraints may restrict which transitions are possible. For a patch touching neither tube require the test for both algebras.

The second assumption is a local initial-value postulate, motivated by evolving a Cauchy surface only inside a compact diamond in a relativistic field theory with local equations. At spacelike separation, the laboratory has not advanced at all. The assumption does not specify a Kraus representation or the action of a selected record. It is stronger than non-signalling of the map from an entire initial to an entire final surface. If a theory only evolves complete preferred slices this premise needs separate justification.

There is no tensor factor for the gravitational field in this statement. On each classical sector the multiplication map from the abstract product of the two laboratory matrix algebras to their generated algebra is onto and injective, since a nonzero representation of a full matrix algebra has zero kernel. Multiplicities inaccessible to any later dynamics can be discarded. A central decomposition or classical histories therefore suffice to work with matrix-valued states. We use finite records below for notation. For standard Borel histories with normal instruments the sums are integrals, using the trace of the record effect as a dominating finite measure at each step and positive matrix densities of the Choi measures.

## Why a conditional local operation follows

Fix the input sector and an A patch. Write the record-labelled Kraus operators as $K_{jr}$ from the two-register algebra to the identified registers, where j is the outgoing history. Put $V=\sum_{jr} K_{jr}\otimes|j,r\rangle$, an isometry. For a unitary U of B, with identity extensions implicit, the unconditioned Heisenberg channel is $\Phi^*(U)=V^\dagger U V$. Then

$$ (UV-VU)^\dagger(UV-VU)=2I-\Phi^*(U^\dagger)U-U^\dagger\Phi^*(U). $$

The right side vanishes by the spectator test. Each individual Kraus operator therefore intertwines all B unitaries. By the matrix-unit commutant it has the form $L_{jr}\otimes I_B$. This includes any conditional measurement backreaction. For B patches exchange A and B. In an empty patch the operators are scalars on both registers. Thus along every history a separable input stays in the separable cone, even upon retaining a subset of classical flags. Averaging and taking limits preserve separability on the finite readouts. This contradicts a genuine entanglement witness. If the complete transmitting gravitational observable algebra were commutative it would supply precisely classical records, so under these hypotheses the gravitational carrier must have noncommuting observables.

## A quantitative version for imperfectly localized readouts

For each advance j take the worst incoming-sector error $\delta_j=\sup_U\|\Phi^*(U)-U\|_\infty$ for the unchanged register. One can instead bound the maximum over a unitary error basis implementing the commutant twirl, for instance Pauli strings. The displayed positive square gives $\|UV-VU\|\le\sqrt{2\delta_j}$. Average $U^\dagger V U$ to get an intertwining contraction W. The average of $VU$ is not used on its own. Writing $\eta=\sqrt{2\delta_j}$, one has $\|W-V\|\le\eta$ and $0\le I-W^\dagger W\le 2\eta I$. In fact the variance identity for the twirl improves the latter upper bound to $\eta^2 I$ by averaging $(U^\dagger VU-V)^\dagger(U^\dagger VU-V)$ and subtracting $(W-V)^\dagger(W-V)$.

Complete W with the additional Kraus operator $(I-W^\dagger W)^{1/2}$, also in the spectator commutant. Put its output in any allowed classical label for that input, or an absorbing failure sector with trivial later dynamics. This produces a genuine separability-preserving comparison step. The two cross terms in $V\rho V^\dagger-W\rho W^\dagger$ cost at most $2\eta$ in trace norm on normalized inputs, including references. The completion costs at most $\eta^2$. Reading records and tracing the environment are contractions. For empty patches it suffices here to use either spectator for the separable comparison. Telescoping gives

$$\inf_{\sigma\ {\rm sep}}\|\rho_{AB}-\sigma\|_1
\le\sum_j \min(2,2\sqrt{2\delta_j}+2\delta_j).$$

A failure sector can equivalently be carried as an extra flag in both channels with identical subsequent local evolution there. For a witness H of operator norm one with nonpositive separable expectation, its positive signal is bounded by the same sum. The estimate applies directly to unconditional outputs. For a heralded witness include its success probability. In a continuum approximation the error sum must be controlled, not merely each individual defect.

## Relation to the gravitational constraint

At leading Newtonian order $\nabla^2\phi=4\pi G\rho$ with fixed boundary data. The exterior flux of its gradient records enclosed mass. Treating all exterior data as a freely preparable tensor factor independent of the masses is not legitimate. Total mass can be a common sector label, whereas position-dependent multipoles need not be central with respect to path recombination. Eliminating the constraint gives a two-body energy $-Gm_Am_B/r_{ab}$ on paths a,b. A putative local advance using that joint operator immediately changes the other laboratory's off-diagonal matrix unit by a phase conditional on the first path. It fails the spectator condition whenever that dependence is nontrivial. A reduced description can be consistent with a causal underlying field theory without that joint term being an admissible patch map.

For equal path amplitudes and phases $\phi_{ab}$, local phase conventions cancel from $\chi=\phi_{00}+\phi_{11}-\phi_{01}-\phi_{10}$. The pure output has coefficient determinant of magnitude $|\sin(\chi/2)|/2$. The optimal overlap with a maximally entangled projector is $1/2+|\sin(\chi/2)|/2$ by the two Schmidt coefficients. Subtracting the separable ceiling gives an operational lower bound on the error sum. This test concerns recombined readouts, not a coordinate potential.

As a negative control a joint nondemolition parity measurement on two plus states produces a Bell state in either flagged branch. Its unflagged channel averages I and $Z_A Z_B$ conjugations and is non-signalling. If the flag is delivered only in the common future, testing signals on the complete slab alone misses the obstruction. The theorem precludes implementing this instrument by the stipulated local advances with only classical intermediate data. The example is not proposed as a gravitational dynamics. It explains why spacelike commutators or a successful entanglement witness alone cannot establish the premises.

## Sources

- [PC-15022](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15022)
- [Gauge dependence of the split](https://arxiv.org/abs/2511.02683)
- [Algebraic local operations and sectors](https://arxiv.org/abs/2512.19806)
- [Classical models and experimental assumptions](https://arxiv.org/abs/2611.38148)
- [Distinguishable matter species](https://arxiv.org/abs/2607.03429)
