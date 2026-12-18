# Partial result: Uniform fragment SDP and trajectory bounds for given macroscopic coarse-grainings

**Scope (Partial result).** We formalize "the same history information" operationally: an observer holding a fragment should be able to flag **any union of histories** by coarse-graining a single readout, with the post-measurement final state approximating the component specified by the chain operators. We give an exact finite SDP for this requirement, bounds independent of the number of histories, and a dynamical residual test against a **given** candidate classical flow and coarse-graining. Note that the criterion takes the proposed macroscopic variables, coarse-grainings, and flow family as given inputs (as the permutation example confirms, redundancy alone does not isolate them); whether an analogous dynamical criterion singles them out automatically from $(H, \psi)$ alone remains **open**. Mean guessing error alone fails even with arbitrarily many disjoint copies.

## One semidefinite program per fragment

For each proposed coarse history family propagate its chain vectors $b_i$ to a common final time. Then $\psi=\sum b_i$ is the unmeasured state and $p_i=\|b_i\|^2$ sum to one for exhaustive projective sequences by recursive completeness. Start with the proposed projective coarse graining itself. For a later arbitrary grouping keep the original additive weights when testing additivity.

For a fragment $F$ minimize $t$ over local effects $M_i\ge0$, $\sum M_i=I$, subject to the following linear inequalities for **all** subsets $S$:
$$
 \|b_S\|^2+\langle\psi|M_S|\psi\rangle-
 2\operatorname{Re}\langle b_S|M_S|\psi\rangle\le t,
 \qquad b_S=\sum_{i\in S} b_i,\quad M_S=\sum_{i\in S}M_i.
$$
Only reduced transition matrices are required. Indeed in a local Naimark dilation with blank ancilla, write $R_i$ for the orthogonal readout projections. The left side is exactly $\|b_S-R_S\psi\|^2$ by compression, with blank factors understood. Conversely every such readout gives feasible effects. Thus $\sqrt{t_*}$ is the optimal worst event error. A redundancy requirement of $r$ independent locations at error $\delta$ is met iff the hypergraph of allowed small fragments with $t_*\le\delta^2$ contains $r$ pairwise disjoint edges. The measurements can then be made simultaneously. Independence here refers to ability to decode separately, not statistical independence of copies. The finite test can be large. For an infinite environment apply the same formulas to the stipulated finite list of candidate fragments or search its finite subfamilies.

Write $e_i=b_i-R_i\psi$. Then $\sum e_i=0$, and any signed sum of these errors has norm at most $2\delta$. Averaging its square over independent signs gives
$$
 \sum_i\|e_i\|^2\le4\delta^2.
$$
In particular mean mistake probability on the branch ensemble is at most $4\delta^2$ by compression onto $I-R_i$. For any selected pair of fragments, the disagreement probability in the actual unmeasured state equals $\tfrac12\sum_i\|(R_i-R'_i)\psi\|^2\le8\delta^2$ by commutation and the triangle inequality in the direct sum. For the law $q_i=\|R_i\psi\|^2$ of a single readout,
$$
 \operatorname{TV}(p,q)\le2\delta,\qquad
 \sup_S\left|\|b_S\|^2-p(S)\right|\le4\delta+\delta^2.
$$
The first follows by Cauchy–Schwarz on differences of squared norms and the second by comparing $b_S$ with $R_S\psi$. For disjoint $S,T$ even the complex cross overlap has magnitude at most $2\delta+\delta^2$. These bounds allow the number of histories to grow. For fixed count $N$, mean mistake probability $\eta$ also implies uniform event error at most $\sqrt{N\eta}$ for that decoder. Indeed $b_S-R_S\psi=(I-R_S)b_S-R_S b_{S^c}$, and both orthogonal parts are bounded by Cauchy–Schwarz on their component mistakes.

## Why the uniform test matters

Start in the uniform unit vector $u$ in dimension $n$, use the coordinate alternatives $i$, then the test $P=|u\rangle\langle u|$ versus $I-P$. Append a unitary recording the second alternative coherently into a flag and copying the coordinate in the resulting state and the flag to each of arbitrarily many initially blank fragments. This is an isometry on the input subspace, extended to a unitary. The chain vectors before this final recording are $u/n$ on plus and $|i\rangle/\sqrt n-u/n$ on minus, with their respective flags. Each fragment guessing $(i,\pm)$ from its copy errs on average by $2(n-1)/n^2$. Even the largest individual off-diagonal overlap is $1/n^2$ in modulus. Yet the additive plus probability is $1/n$ while the coherent plus probability is one. Thus the uniform error cannot vanish. The counterexample concerns inference from approximate records, not the selection of an inconsistent family as classical.

**Comparison with `arXiv:2610.09845` (Eq. (51) and Sec. V) and Gell-Mann–Hartle strong decoherence (`arXiv:gr-qc/9509054`).** In `arXiv:2610.09845`, Eq. (51) proves $|\langle\psi(\mathbf{x})|\psi(\mathbf{x}')\rangle| \le \min_F B_F(\mathbf{x}|\mathbf{x}')$ via triangle and Cauchy–Schwarz inequalities, where $|\psi(\mathbf{x})\rangle$ are the **normalized** branch states; its containment remark applies to normalized branch overlaps, and Section V already requires the record condition to hold for every coarse-graining $S$. In our $n$-dimensional example above, the $1/n^2$ entry $\langle b_{i,+}, b_{j,+}\rangle = 1/n^2$ is an **unnormalized** decoherence-functional entry: the normalized `'+'` branch states $|\psi(i,+)\rangle = u$ are all identical with normalized overlap $1$, and the fragments do not distinguish them, so the example does **not** exhibit a gap in Eq. (51). Instead, it illustrates operationally why small *unnormalized* pairwise decoherence entries and vanishing *mean* guessing error ($2(n-1)/n^2$) fail to control coarse-grained unions ($1/n$ vs $1$). Similarly, Gell-Mann and Hartle's strong decoherence (`arXiv:gr-qc/9509054`) treats exact orthogonal record projectors ($b_S \perp b_{S^c}$, $\delta = 0$). What goes beyond `arXiv:2610.09845` (Sec. V) and `arXiv:gr-qc/9509054` here is: (1) the explicit finite-fragment SDP in §1 computing the exact optimal worst-subset error $\sqrt{t_*}$ directly from reduced transition matrices; (2) the alphabet-size-independent error constants under the subset-uniform bound $\delta$ ($\sum_i \|e_i\|^2 \le 4\delta^2$, $\mathrm{TV}(p,q)\le 2\delta$, $\sup_S|\|b_S\|^2-p(S)|\le 4\delta+\delta^2$, fragment disagreement $\le 8\delta^2$, disjoint cross-overlap $\le 2\delta+\delta^2$), improving the $\sqrt{N\eta}$ bound of mean-mistake decoders; and (3) the direct Hamiltonian residual identity $\mathbb{E}_p r_{ij}^2 = \sum_a \mathrm{Tr}\,\rho_j (U_j^\dagger Z_{j+1}^a U_j - F_j^a)^2$ and Lipschitz trajectory bound in §3.

## Dynamics and selection

Fix physically resolved times, candidate macroscopic variables with cells of radius at most $h$, and the classical law to be tested. For example use a prescribed flow, or fit within an a priori restricted family on training preparations and require the same law on validation preparations. One may fix scales for position and momentum separately. An arbitrary lookup table fitted to the tested path is excluded. The following is a branch-probability criterion with a sufficient differential certificate.

For each word of cell centers $z_{i,k}$ compute
$$
 d_i=\inf_{z\ \mathrm{allowed}}\max_k
 \|z_{i,k}-\varphi_{t_k-t_0}(z)\| .
$$
Here the initial values range over a fixed compact physical domain and $\varphi$ is the classical flow. Among the redundantly recorded families keep those with $p\{d_i>w\}\le\eta$. This is an exact selection rule at center resolution. Moving within cells shifts the distance by at most $h$. By the bounds above, the **actual record** is in a classical tube of width $w+h$ except for probability at most $\eta+2\delta$, and coherent coarse probability for the exceptional event is at most $\eta+4\delta+\delta^2$. No enumeration of all classical paths is essential. If the step maps have Lipschitz constants $L_j$ and $r_{ij}=\|z_{i,j+1}-\varphi_{\Delta t_j}(z_{i,j})\|$, initialization at the first center gives
$$
 d_i\le\max_k\sum_{j<k}r_{ij}\prod_{j<l<k}L_l .
$$
Use admissible first centers or add propagated initial error. Conversely a trajectory within $w$ requires $r_{ij}\le(1+L_j)w$.

A useful direct Hamiltonian test avoids probabilities of individual long words. For equal time steps let $Z_j^a$ be the cell-center observable of coordinate $a$ at step $j$ and $F_j^a$ the diagonal observable of its classically updated value on each cell. With $\rho_j$ the nonselective branch state just after the projections and $U_j$ the next propagator,
$$
 \mathbb E_p r_{ij}^2=
 \sum_a\mathrm{Tr}\,\rho_j (U_j^\dagger Z_{j+1}^a U_j-F_j^a)^2 .
$$
This follows by expanding on the old cells where $F_j^a$ is scalar and summing the new projective probabilities. It does not require commutation across times. The same identity holds for variable steps. Minkowski bounds the root mean square of the displayed upper estimate for $d_i$ by the sum of the step RMS errors times their respective maximum later amplification factors. Divide its square by $w^2$ for a bound on $\eta$. Thus approximate dynamical closure on the occupied branches suffices even if the operator-norm error on unoccupied states is large.

Require nontrivial resolution, for example a prescribed minimum spread over macroscopically separated initial cells or discrimination of specified preparations, and fix a minimum observation duration and redundancy. In a scaling regime take $\delta,\eta,h$ and the relative classical tube width to zero in macroscopic units. Equivalent descriptions may be retained. A reversible permutation of a finite classical phase grid with initially superposed distinct paths and coherent fresh copies of every visited cell into each of $r$ tapes attains zero errors when the tested update is that permutation. Changing the permutation while keeping the copies perfect confirms both that dynamical closure is an independent test and that redundancy alone does not determine the coarse-grained variables or classical flow (so automatic selection of those variables from $(H, \psi)$ alone remains open). The rule concerns sampled histories. A continuous interpolation requires a bound on motion between samples. No preferred ontology or common refinement of arbitrary competing families is assumed.
