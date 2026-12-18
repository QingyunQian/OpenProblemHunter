# What a recovery extremum actually tests

**Claim (`partial result`):** This submission gives (i) a **conditional** negative answer to whether optimal recovery alone implies quantum extremality—assuming that the fixed low-energy spectator rails are counted as bulk-field entropy between $A$ and $X$ rather than fixed edge/area entanglement of the encoding—and (ii) a **conditional** first-order shape-derivative transfer criterion in which calibration $dI(R:E)[H] = c\,dQ[DH] + e(H)$ and dense range (coverage) of $D$ are **assumed hypotheses** rather than derived or verified on a concrete code (such as `arXiv:2606.22598`). Notice also that the accompanying script `check.py` checks only two elementary rational arithmetic identities (and computes no entropy, Schmidt spectrum, or quantum shape derivative), so it does not numerically illustrate the obstruction.

## Information lost in decoding

Work with a fixed bipartition and a pure encoding of the maximally entangled input. After the two decoding unitaries let the pure state be $\rho_{RBE}$, where $E$ contains everything discarded, including any purifying environment. Write $F=S(B)-S(BR)$. Then
$$
F=S(R)-I(R:E).
$$
Consequently the variational problem is to minimize reference leakage. Neither the entanglement across the interface within $E$ nor a choice of geometric surface appears separately in this formula.

For an actual decoder variation $U(s)=e^{-isH}U$, $H=H_A+H_{\bar A}$, define $K_D=-\log\rho_D$ on the support, lifted to the full space. With zero continuation on the kernel,
$$
dF(H)=\operatorname{Tr} H\,[-i[\rho,K_B-K_E]] .
$$
This follows from purity and the entropy variation. In finite dimension a smooth unitary curve gives eigenvalues emerging from zero of order at most in magnitude $O(s^2)$ by positivity and a kernel compression, so their entropy change is $o(|s|)$. Independent local variation therefore sets the two local partial traces of the displayed commutator to zero. This test uses the decoded Choi state, not an assumed area operator.

## A spectator obstruction even for a semiclassical code

Start with any such bulk code, including an approximate one. Tensor its encoding with a fixed low-energy pure matter state in two extra rails, one on each side of a smooth reference cut. Allocate their physical registers to the two sides and discard them in the original recovery. To make the optimal-value argument entirely explicit take a recoverable factor code
$$
V|i,j\rangle=|i\rangle_A|j\rangle_{\bar A}|\chi\rangle_{A'\bar A'}|\zeta\rangle .
$$
The fixed edge pairs in $\chi$ may represent a fine discretization of the interface, with entropy in units of $1/(4G)$. An identity decoder recovers $i,j$ and saturates $F\le S(R)$ regardless of either fixed state. This is also the zero-error subcase of an approximate code. More generally a change of a **fixed** spectator by a physical product unitary can always be undone inside the optimizing unitaries, leaving the whole optimization equivalent for an imperfect encoding too.

For a continuum realization of the spectator take a single excitation in orthogonal spatial bins refining a smooth wave packet across a bulk collar, all other bins empty. Use the tensor product of local occupation spaces. For a cut $X_s$ the state has Schmidt weights $p(s),1-p(s)$ given by the integrated intensity on the two sides. This follows by splitting the one-particle creation operator into its two restrictions. Take an interior patch of a planar cut, with displacement $s f(y)$ of compact support along its normal. Arrange $p(0)=1/4$ and
$$
p'(0)=\int f(y)|\zeta(0,y)|^2\,dy>0 .
$$
For instance use a smooth positive normal density with that quantile at zero and a tangential density supported where $f=1$. The area of the graph has zero first variation at zero. The spectator contributes $(\log 3)p'(0)$ to the bulk entropy derivative. All other matter can be held fixed with zero derivative. This construction takes the continuum limit of the bin probabilities before the shape derivative. A product vacuum for the bins contributes no cut term. An additional common vacuum or geometric background cancels in the comparison.

In fact two different packets with the same mass on either side at zero and different boundary densities are related by separate unitaries on the two bin sets at zero. Thus even the optimized problem **with all its decoder variations up to a reparametrization** is identical while the shape derivatives differ. At most one can be stationary for the same background contribution.

**Condition on bulk-entropy identification (scope caveat):** Notice that the extra spectator rails carry a **fixed** state $|\zeta\rangle$ that is not part of the logical (bulk) input $|i, j\rangle$ and is discarded by the decoder. Consequently, this obstruction holds **conditionally on identifying the cut-dependent entropy of those fixed spectator rails as part of the bulk field entropy between $A$ and $X$**; if instead any state-independent fixed rail entanglement is attributed to the fixed edge/area entanglement of the encoding map $V$ rather than bulk matter entropy, the spectator comparison does not force a bulk-extremality mismatch. More generally, enforcing a bulk equation tying area variation to the spectator state would supply additional dynamical structure beyond decoding.

## First-order transfer theorem

Fix the target bulk state. Let $T$ be the real linear space of two-sided attainable recovery velocities, modulo redundancies if desired. Let $D:T\to V$ assign the normal displacement of the homologous surface to each velocity, eliminating pure reparametrizations and holding the anchor fixed. Let $Q$ be the generalized entropy of that state. Suppose, at the reference point, for some nonzero $c$,
$$
dI(R:E)[H]=c\,dQ[D H]+e(H).
$$
This is a checkable calibration condition. In a regulated basis measure the left side by the negative commutator trace above. On the right the area part is the first variation of the reconstructed metric area divided by $4G$ and the matter part is the contraction of the region-state derivative with its modular Hamiltonian after a specified identification of the regions. Calibration for a non-Choi target requires an additional state comparison. Equality of entropy **values at one cut** does not establish it.

At a decoder extremum with $e=0$, precisely the deformations in the range of $D$ are tested. All continuous shape covectors are forced to vanish iff this range is dense in $V$ (surjective in finite dimensions). Sufficiency follows by continuity, necessity for this implication follows by separating any proper closed range with a nonzero annihilating covector. With an independently known restricted space of possible covectors the exact criterion is that its intersection with the annihilator be zero. A more general linear response map from shape covectors to leakage derivatives works iff it is injective on the allowed covectors. One-sided variations give inequalities unless opposite velocities are also accessible.

For a finite regulator, if $D$ has a right inverse of norm $C$, $\|e\|\le\eta$ and the decoder gradient has norm at most $\delta$, then
$$
\|dQ\|\le C(\eta+\delta)/|c|.
$$
Apply the equality to a lift of each unit displacement. The product on the right must tend to zero to infer stationarity from this estimate as the regulator is removed. This explains why a pointwise small recovery error by itself is inadequate. Both the calibration relation $dI(R:E) = c\,dQ\circ D + e$ and the coverage condition on $D$ are conditional hypotheses of this criterion; no concrete code is analyzed or checked here to establish when they hold.

## Scope of finite checks (`check.py`)

`check.py` verifies only two elementary rational arithmetic identities: (1) normalization of piecewise-linear densities on $[-1, 1]$ sharing an endpoint value $d \in \{1/8, 3/8\}$ with total weights $(1/4, 3/4)$, and (2) the algebraic right-inverse property of a $2\times 3$ lift matrix. It computes **no** von Neumann entropy, Schmidt spectrum, or quantum shape derivative and therefore does not numerically illustrate the entanglement or spectator obstruction.
