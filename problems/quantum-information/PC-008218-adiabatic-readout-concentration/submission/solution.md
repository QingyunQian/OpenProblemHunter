# PC-8218 · A sharp obstruction for distribution-preserving adiabatic gap amplification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Amplifying adiabatic ground-state gaps on expander interaction graphs](https://openrsi.foundation/openrsi-physics/commons/p/PC-008218/)

**Partial result**

A bounded-error adiabatic computation exists for which any unique-ground-state constant-gap output obeying the incident-strength bound has direct readout distribution at total variation distance at least $1/3-o(1)$ from the original. This is sharp. Even without distribution preservation, for relations with separated valid strings any such output must put essentially all its successful probability on a single answer.

The distribution obstruction applies even with arbitrarily many spectator ancillas. If the task means only that a deterministic answer must be correct with bounded error, the obstruction alone does not rule out a compiler. Direct readout means measurement of distinct designated qubits without an unrestricted decoder.

## 1. A bound involving only the readout wires

Let $H'=\sum h_S$ have a unique ground vector $\Omega$, gap $\Delta$, term support size at most $k$ and $\sum_{S\ni i}\|h_S\|\le J$ at every site. Consider a readout of $m$ distinct qubits in any fixed product basis. For **every** real 1-Lipschitz function $F$ of the output in Hamming distance, its diagonal operator $D$ satisfies
$$\Delta\,\mathrm{Var}(F)\le \langle D(H'-E_0)D\rangle
=\tfrac12\langle [D,[H',D]]\rangle
\le \tfrac12 k J m .\tag{1}$$
For the last inequality condition on all measured bits outside a given term. The term preserves each resulting block. In each block $D$ has range of width at most $s=|S\cap\mathrm{readout}|$, so subtract the midpoint in that block. This commutes with $h_S$, and the new diagonal operator has norm at most $s/2$. Thus the double commutator has norm at most $s^2\|h_S\|$. Use $s^2\le ks$ and sum. This derivation, related to the concentration results of [2], is independent of the unmeasured register size and permits a nonlinear $F$.

If $A,B$ are sets of outputs at Hamming distance at least $d$, use $F=\mathrm{dist}(\cdot,A)$ and two independent draws in the variance formula. For the output law $\mu$,
$$\mu(A)\mu(B)\le kJm/(2\Delta d^2).\tag{2}$$
In particular a geometrical expander cannot remove the bound.

## 2. A three-local efficient input path

For $m\ge 6$ use the words $w_j=1^j0^{m-j}$, $0\le j\le m$. Choose terminal probabilities
$$p_0=\tfrac23,\quad p_m=\tfrac13-\tfrac1m,\qquad p_j=\frac{1}{m(m-1)}\quad(0<j<m).$$
Interpolate linearly from uniform probabilities on these words to $p$, writing $\pi_j(s)$ for the result. Add a unit diagonal penalty for each occurrence of $01$. For $1\le j\le m$ add a projector on bit $j$ onto the normalized vector
$$\sqrt{\pi_j}|0\rangle-\sqrt{\pi_{j-1}}|1\rangle$$
controlled on its immediate left neighbor being one and immediate right neighbor being zero, with fixed virtual neighbors $1,0$ at the outer ends. All terms have bounded strength and range. These are smooth matrices with efficiently computable entries and polynomially bounded derivatives since every $\pi_j$ is at least $m^{-2}$. The sum has polynomial derivative as well.

Flipping a controlled bit never alters the set of $01$ occurrences. The invalid sector consequently costs at least one. On the valid words the projectors link just consecutive $j-1,j$, giving the unique zero vector up to scalar $\sum_j\sqrt{\pi_j}|w_j\rangle$. The uniform initial clock can be prepared by proceeding left to right. Given that the first $j-1$ bits are ones, choose its rotation so $\Pr(\text{bit }j=0\mid 1^{j-1})=1/(m-j+2)$. Once a zero occurs subsequent bits stay zero. This coherent circuit needs only the immediately preceding bit as control.

For an amplitude vector $\sqrt{\pi_j}f_j$, the energy is
$$\sum_{j=1}^m \frac{\pi_{j-1}\pi_j}{\pi_{j-1}+\pi_j}|f_j-f_{j-1}|^2
\ge\frac1{2m^2}\sum_j |f_j-f_{j-1}|^2.$$
The weighted variance of $f$ is at most $m\sum_j |f_j-f_{j-1}|^2$ by telescoping between pairs. This proves a uniform-in-path lower bound $1/(2m^3)$ on the gap. Reading all bits returns the answer $0^m$ with probability $2/3$.

## 3. Optimal obstruction and its scope

Let $\mu$ be any direct readout law from an output path meeting the constant gap and strength requirements. By (2),
$$\mu(0^m)\mu(1^m)\le kJ/(2\Delta m).$$
If it gives the same answer with probability at least $2/3$, its mass on $1^m$ is at most $3kJ/(4\Delta m)$. Therefore
$$d_{\rm TV}(\mu,p)\ge \tfrac13-\frac1m-\frac{3kJ}{4\Delta m}.$$
Even without requiring success the smaller endpoint mass is $O(m^{-1/2})$, with the same limiting lower bound on distance. This constant is sharp. The constant product Hamiltonian penalizing every one has deterministic answer and distance exactly $1/3$. Add penalties $|11\rangle\langle11|$ on all edges of any bounded-degree expander to obtain the full support condition with the same unique vacuum and gap at least one. Thus distribution preservation, even with fixed error below $1/3$, is ruled out for a genuine uniformly described efficient input. Neither a many-body state-preservation hypothesis nor degeneracy arguments are involved.

## 4. A consequence when only success for a relation is required

Suppose success means outputting **any** valid word of a set $C$ of minimum distance $d$, and let $p_*=\mu(C)\ge2/3$. Write $\epsilon=kJm/(2\Delta d^2)$. Every bipartition of $C$ has product of its two masses at most $\epsilon$ by (2). If every word has mass at most $p_*/2$, greedily collect words until their combined mass reaches $p_*/4$. It is at most $3p_*/4$, forcing $\epsilon\ge 3p_*^2/16$. Otherwise some word $c$ has mass above $p_*/2$ and applying the bound to $\{c\}$ versus its complement in $C$ gives
$$\mu(c)\ge p_*-2\epsilon/p_*.$$
Thus when $d\gg\sqrt m$ a single word takes all but $o(1)$ of the valid mass, regardless of the number of possible answers.

In particular a universal success-only converter for direct relation outputs would yield pseudodeterministic quantum algorithms for them. Repeating each of $r$ answer bits $r^2$ times within the output specification gives $m=r^3$ and $d\ge r^2$. Such repetition can be included at the circuit stage of a circuit-to-adiabatic computation. Polynomial-time preparation to a sufficiently small fixed error still gives one distinguished answer with probability bounded above one half, which can be amplified by independent repetition and majority of entire words. This implication does not posit a separation of the complexity classes. A general decoder allowed to copy one measured bit arbitrarily many times would invalidate the readout premise. For a single deterministic decision bit, (2) imposes no asymptotic restriction and that version remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008218/)

[1] Aharonov et al., [The Detectability Lemma and Quantum Gap Amplification](https://arxiv.org/pdf/0811.3412), discussion of adiabatic computation. The earlier [challenge on spectator edges](https://github.com/OpenRSI-Foundation/physics-commons/issues/4568) addresses the graph hypothesis.

[2] Kuwahara et al., [Local reversibility and entanglement structure of many-body ground states](https://arxiv.org/abs/1502.05330), for concentration and macroscopic observables.

[3] [Pseudo-deterministic Quantum Algorithms](https://arxiv.org/abs/2602.17647), on the separate notion of a reproducible output for a multivalued problem. See also [circuit simulation](https://arxiv.org/abs/quant-ph/0405098) for the adiabatic implementation.
