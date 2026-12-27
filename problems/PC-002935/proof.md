# Thermal writing from the BDL vacuum with a time-independent quasi-local generator

## Claim

Fix the substitution scale in [Balasubramanian, Davydova and Lin](https://arxiv.org/pdf/2605.10943) (BDL) and use their physical commuting-check Hamiltonian $H$ in unit-defect convention. There is a family of time-independent reversible thermal Lindblad dynamics that, at sufficiently low **fixed positive temperature**, sends any encoded ground qubit, including its reference, to the BDL decoder frame with Gibbs syndromes to inverse-polynomial accuracy in polynomial time.

The interaction bound is uniform with a **stretched-exponential tail in physical radius**. For any fixed inverse-polynomial accuracy one may even omit jumps outside a polylogarithmic radius. The result does not give constant range. No external classical controller, syndrome history register or time-dependent cooling is used during evolution. The generator is engineered and need not be a primitive bath.

## 1. Prior ingredients and conventions

I use the history gas in [X. Wang, Local thermal encoding from an unknown codeword in a recursive three-dimensional quantum memory](https://zenodo.org/records/25305849/files/Wang-P10-Local-Thermal-Encoding.pdf), Sections 3–5. Wang gives a classical insertion/deletion sampler and active Pauli writer. A related quasi-local approach under sparse metacheck hypotheses is [arXiv:2507.10976](https://arxiv.org/abs/2507.10976). Here the step is to realize moves as physical energy eigenoperators without auxiliary memory and make **both** directions rare for large moves, while preserving polynomial equilibration from the vacuum.

For clarity, the specific inputs and minor graph convention are as follows.

* In each sector, every legal syndrome $s$ has a deterministic record of successive syndromes $T(s)$, viewed as a set of occupied bits. The elementary coarsening and correction tables have bounded read sets and bounded fanout. Legality can be checked by the local lift identities and the bounded terminal test, since an accepted terminal preimage lifts step by step. See BDL Theorems 4.6–4.7, and Wang (3.1)–(3.3). With $w=|s|>0$, at most $4w$ bits are occupied and none above height $2\lfloor\log_2 w\rfloor+1$. This uses the factor two reduction every two steps.
* Join all inputs of each output or validity test into a clique, join outputs to inputs, and also clique the full read set for each local correction bit. Use tables vanishing at zero for the outputs and corrections. The graph still has bounded degree $D$. The last clique convention ensures that the decoder correction of a union is the binary sum of the separate corrections. Indeed a read set sees occupied inputs from at most one component. Every local computation therefore splits on restricting to components, including tests and the deterministic outputs. Conversely pairwise separated components glue by the same argument. Corrections at different levels lift linearly, giving the assertion about the final Pauli. This is the restriction and gluing argument of Wang's Lemma 3.1 with the extra read sets.
* A species $\gamma$ is a connected nonempty legal history. It has physical syndrome $s_\gamma$ and weight $w_\gamma=|s_\gamma|$. Packings are families with pairwise disjoint nonadjacent histories. They are in bijection with physical legal syndromes. Energy is additive, and their Gibbs weight is proportional to $\prod_\gamma z^{w_\gamma}$ with $z=e^{-\beta}$. There are at most $C^m$ weight-$m$ species through a given history vertex by traversing spanning trees on at most $4m$ vertices. A weight-$k$ species conflicts with at most $C_1 k C^m$ such species, including itself, since its closed neighborhood has at most $4k(D+1)$ vertices.

The same description holds in the dual sector. Fix the recovery convention once, writing $R(s)$ for the physical Pauli from the two sector corrections. An encoded input at syndrome $s$ is represented by $R(s)\rho_0 R(s)^\dagger$ for ground input $\rho_0$, allowing a reference. Pauli phases have no effect here.

## 2. Reversible physical jumps

For one species let $P_\gamma$ test that every history coordinate in its **closed** neighborhood is zero. This is a diagonal function of the commuting physical checks in that sector. Let $F_\gamma$ be the lifted correction Pauli of the isolated species and put
$$
 A_\gamma=F_\gamma P_\gamma,\qquad
 a_m=e^{-\alpha m},\qquad
 J_+=\sqrt{a_m z^m}\,A_\gamma,\quad
 J_-=\sqrt{a_m}\,A_\gamma^\dagger,\qquad m=w_\gamma .
$$
The initial space is exactly the packings admitting insertion. The final projector $F_\gamma P_\gamma F_\gamma^\dagger$ tests presence of that component, by restriction and gluing. Acting on the admissible space adds $m$ physical defects with no cancellations. It leaves the other sector's syndrome unchanged. Thus $[H,A_\gamma]=m A_\gamma$. On encoded blocks the two moves preserve the entire input because $F_\gamma R(s)$ and $R(s\oplus s_\gamma)$ differ at most by phase.

Use the sum of standard GKLS dissipators for both jumps for each species in both sectors, optionally with the Hamiltonian evolution by $H$. In the Heisenberg picture the jump maps $Y\mapsto A_\gamma^\dagger Y A_\gamma$ and $Y\mapsto A_\gamma Y A_\gamma^\dagger$ are KMS adjoints up to a factor $e^{\beta m}$ for the adjoint of the first, by $\rho_\beta^{1/2}A_\gamma=z^{m/2}A_\gamma\rho_\beta^{1/2}$. Their coefficients balance. The loss projectors commute with $\rho_\beta$. This proves quantum detailed balance of the dissipator on the entire Hilbert space. The diagonal encoded blocks evolve exactly as a classical insertion/deletion process. The logical factor is unchanged on every such branch.

## 3. Physical locality

For a weight-$m$ species its neighborhood reaches only $O(1+\log m)$ levels. To test an occupied bit at height $j$ one needs only its downward dependency cone, of size at most $B^{j+1}$ for a fixed $B$. Similarly the correction lifts down through bounded-size replacements for at most that many levels. The zero-input property leaves no correction above the last occupied layer except bounded terminal conventions. The connected support spans $O(m)$ graph steps. A step at height $j$ has fine-scale length at most $O(\lambda^{j+1})$ for a fixed substitution dilation, as in Wang Section 5. Therefore $P_\gamma$, $F_\gamma$ and their product are supported in one ball of radius at most $K m^p$ about a physical anchor, with $K,p$ fixed. No test for absence of arbitrary remote large components is needed.

There are polynomially many candidate anchors in $m$ whose balls can touch one site, by the physical density bound. For $\alpha$ sufficiently large the sum per site of the completely bounded generator norms of terms of weight $m$ is bounded by $\mathrm{poly}(m) C^m e^{-\alpha m}$. This follows directly from the two contractions in the jump formula and the anticommutator. Increasing $\alpha$ also suffices for summability of the jump norms themselves. Summing above radius $R$ gives $O(e^{-c R^{1/p}})$. The generator strength per site is finite independent of system size.

## 4. Why slow deletion does not prevent writing

First truncate to $m\le M$ and start empty. This process stays in the truncated gas, is irreducible there by deletion and insertion and has the corresponding conditional Gibbs law. Couple two packings using common deletion clocks of rates $a_m$ and common insertion attempts of rates $a_m z^m$. Measure their disagreement by
$$
 d(S,T)=\sum_{\gamma\in S\triangle T} w_\gamma/a_{w_\gamma}.
$$
A deletion of a disagreeing species of weight $k$ contributes drift $-k$. Any new disagreement from an insertion attempt must conflict with some old disagreement. Charging to all such blockers bounds the positive drift per weight-$k$ disagreement by
$$
 \sum_{m\le M} C_1 k C^m a_m z^m\,m/a_m
 \le k/2
$$
for sufficiently small fixed $z$. Thus the expected distance contracts at rate at least $a_M/2$. For $N$ total checks the maximum distance is at most $2N/a_M$. The coupling inequality gives error at most $(2N/a_M)\exp(-t a_M/2)$ for the two sectors combined. The metric precisely cancels the slow rate in the birth contribution.

Deleting an occupied species is injective when the species is specified. Consequently the full Gibbs mass omitted by truncation is at most $N\sum_{m>M}(Cz)^m$. For the untruncated generator, a run from the vacuum can differ from the truncated run by time $t$ with probability at most
$$
 t N \sum_{m>M}(Cz)^m e^{-\alpha m}.
$$
The first exceptional event would have to be an insertion. Choose
$$
 t=2e^{\alpha M}\log(6N e^{\alpha M}/\varepsilon),\qquad
 M=\lceil K' \log(2N/\varepsilon)\rceil
$$
with sufficiently large constant $K'$. The $e^{\alpha M}$ cancels in the tail comparison. The three errors sum to at most $\varepsilon$ for $0<\varepsilon<1/2$. The time is polynomial in $N/\varepsilon$. Since the decoded blocks are orthogonal and retain the input, the TV bound is also a trace-distance bound uniform over reference states.

The truncated realization already achieves the same accuracy on the stated time scale. Each jump can use the Boolean function of its local checks directly, with no stored coarse bits in the model. This construction answers the quasi-local variant. Replacing these collective jumps by bounded-range physical updates with size-independent rates is still open here.
