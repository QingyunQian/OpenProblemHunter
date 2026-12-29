# A common stabilizer basis can be nonlocal

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the codes, geometry and finite propagation hypothesis of [the monomial theorem](monomial.md), with $R_0>\rho+16s$ in place of its initial radius bound. We replace the monomial hypothesis on $U$ by a condition on certain conjugated Paulis. Keep $P_w=X^{w_X}Z^{w_Z}$ and the notation of Section 1 there. Put
$$
    V_x=UP_xU^\dagger,\qquad K_{x,y}=[V_x,P_y],\qquad
    W(x,y,z)=[K_{x,y},P_z].
$$

**Theorem.** Suppose there is one binary Lagrangian $\Gamma$ of the output Pauli space such that for all $x\in C_1,y\in C_2$ and every physical one-site Pauli $P$, the operator $K_{x,y} P K_{x,y}^\dagger$ is monomial in the joint eigenbasis of $\Gamma$. Then $U$ induces a Clifford isomorphism of the codes, in the sense of [the monomial theorem](monomial.md).

A Lagrangian is a maximal subspace with zero symplectic pairing. Its commuting Hermitian Pauli representatives give a basis of one-dimensional joint eigenspaces. The assumption concerns the permutation of these rays. We place no geometric restriction on $\Gamma$ or on the entanglement of its basis vectors. Every Pauli permutes the rays, transitively since the characters obtained by symplectic pairing exhaust their differences.

This includes any bounded-propagation $U$ of the form $C_{\rm out} M C_{\rm in}$ with arbitrary Clifford factors and a computational-basis monomial $M$. Take the output basis obtained by applying $C_{\rm out}$ to the computational basis. In this basis every $V_x$, every Pauli, hence every required conjugate is monomial. Only the overall $U$ needs bounded propagation. This covers generalized semi-Clifford unitaries, including the first four physical hierarchy levels by [*When is the Clifford hierarchy generalized semi-Clifford?*, Theorem 1(2)](https://arxiv.org/pdf/2610.06402#page=2). The same source, Theorem 1(4), gives examples outside the generalized semi-Clifford class starting at level five. We do not infer the common-basis hypothesis for all of level five.

## 1. A local rule for displacements and phases

Fix a unit vector $|t\rangle$ from the $\Gamma$ basis with $\Pi'|t\rangle\ne0$, where $\Pi'$ projects onto the output code. A Pauli label moving $|t\rangle$ to a specified basis ray is determined modulo $\Gamma$. Our aim is a particular decomposition
$$
                W|t\rangle=e^{2\pi\mathrm i h}P_b|t\rangle        \tag{1}
$$
where $b$ is a full binary Pauli label, each bit given by a local rule, and $h$ is a sum of local terms. A choice of a global representative of the coset of $\Gamma$ need not have these properties.

Set $a=4s$. The word $K_{x,y}$ has four occurrences of $U$ or its inverse. For $z_j$ the restriction of $z$ to qubit $j$ extended by zeros, put
$$
   L_j=K_{x,y}P_{z_j}K_{x,y}^\dagger,\qquad
   D_j=L_{j-1}\cdots L_1P_z^\dagger .
$$
Then $W=L_n\cdots L_1P_z^\dagger$. The $L_j$ commute because their unconjugated one-site factors commute. The operator $L_j$ is supported within $a$ of $j$ and depends only on $x,y$ in that ball and on $z_j$. Indeed, conjugate from the innermost factor outwards. Each $U$ or inverse enlarges support by at most $s$, and each Pauli conjugation reads only its restriction to the current support. The dependence includes the full operator phase.

For each Pauli label $c$ supported within $a$ of $j$ consider the number
$$
                m_{j,c}=\langle t|D_j^\dagger P_c^\dagger L_jD_j|t\rangle .
$$
At least one has modulus one. In fact $D_j|t\rangle$ and $L_jD_j|t\rangle$ are basis rays up to phase. Expand the local $L_j$ in Paulis on its ball. At least one term sends the first ray to the second, since the Pauli images are all basis rays and the coefficient of the second ray in the result is nonzero. For such a label the assertion follows. This argument does not assume absence of interference among the terms.

Each $m_{j,c}$ reads the three labels only within $3a$ of $j$. All earlier $L_i$ farther than $2a$ away commute with $P_c$ by disjoint supports, with $L_j$ and with the rest of the $L_i$. They therefore cancel exactly. Each remaining factor is supported in the radius-$3a$ ball about $j$ and reads the labels there. The outside part of $P_z$ cancels as well. Although the vector $|t\rangle$ can be entangled across this ball, it is fixed independently of the three labels.

Choose a label $b_j$ with $|m_{j,b_j}|=1$ using a fixed tie rule, preferring $z_j$ whenever possible. Put $e^{2\pi\mathrm i h_j}=m_{j,b_j}$. Equality in the unit-vector inner product gives
$$
                    L_jD_j|t\rangle
                          =e^{2\pi\mathrm i h_j}P_{b_j}D_j|t\rangle .
$$
Substituting successively starting at the last step proves (1) with
$$
     b=z+\sum_j b_j,\qquad
     e^{2\pi\mathrm i h}P_b
          =e^{2\pi\mathrm i\sum_j h_j}P_{b_n}\cdots P_{b_1}P_z^\dagger .
$$
Each bit of $b$ reads at most radius $4a$ around it. The phase $h$ is a sum of terms within that radius as well. In addition to the $h_j$ there are the one-site inverse signs and pairwise crossing signs from
$$
                       P_cP_d=(-1)^{c_Z\cdot d_X}P_{c+d}.        \tag{2}
$$
Each crossing can be taken site by site, with both contributing labels reading within $4a$ of the shared site. When $x,y$ or $z$ is zero, $L_j=P_{z_j}$, so the preferred choice gives $b_j=z_j$ and $h_j=0$. Hence $b=h=0$ then. As in Section 2 of [the monomial theorem](monomial.md), subtracting the values at zero slot by slot normalizes the phase summands separately.

## 2. Changes by a single row

Use (1) of [the monomial theorem](monomial.md) for the input and output Pauli spaces. Its proof and the local generation of the output stabilizer use only propagation and the mapping of the codes. Let $S'(P)$ be the binary labels of output stabilizers wholly supported on qubits in a vertex set $P$, and let $\Gamma(P)$ be the elements of $\Gamma$ wholly supported there.

Toggle a generator in one slot centered at $p$ and denote the new data by $\widetilde W,\widetilde b$. By the prefix argument of Section 2 of [the monomial theorem](monomial.md), $T=\widetilde W W^\dagger$ is supported within $\rho+8s$ of $p$. It fixes $\mathcal Q'$ pointwise. Also $\delta=\widetilde b+b$ is supported in $J=B_{\rho+4a}(p)$ by the local bit rule.

We claim
$$
                            \delta\in S'(J)+\Gamma(J).            \tag{3}
$$
Indeed $|t'\rangle=W|t\rangle$ is a $\Gamma$ basis ray with nonzero projection onto $\mathcal Q'$. By (1), $T|t'\rangle$ is proportional to $P_\delta|t'\rangle$. Let $P_J$ project onto the common positive eigenspace of output stabilizers supported in $J$, extended by identity elsewhere. By the reduced-projector argument of Section 1 of [the monomial theorem](monomial.md), $P_JT=P_J$. Thus $P_J P_\delta|t'\rangle$ is proportional to $P_J|t'\rangle\ne0$. The stabilizer expansion of $P_J$ gives some $c\in S'(J)$ for which $\langle t'|P_c P_\delta|t'\rangle\ne0$. A Pauli has nonzero expectation on this ray only if its label belongs to $\Gamma$. Since $c+\delta$ is supported in $J$, this proves (3).

## 3. Simultaneous lift and the exceptional region

Apply Section 3 of [the monomial theorem](monomial.md) with
$$
 E(P)=\{\text{binary Pauli labels supported on qubits in }P\},
 \qquad D(P)=E(P)/(S'(P)+\Gamma(P)).
$$
For clarity, the zero-chain now places the two label bits per qubit at its center. The proof by pairing evaluations differing by a row uses (3) and $\rho+4a<R_0$. The rest of the one-chain and two-chain descent uses only functoriality of $D$. Lift the final residual at every nonexceptional vertex $v$ by a choice of decomposition in $S'(B_{R_3}(v))+\Gamma(B_{R_3}(v))$, taking both terms zero at zero. Restore the actual output stabilizer signs in the first term and choose the sign fixing $|t\rangle$ in the second. Let the products over vertices be $S$ and $G$, respectively. Thus $\Pi' S=\Pi'$ and $G|t\rangle=|t\rangle$. Each factor reads only the three labels inside its radius-$R_3$ ball and is the identity if any local argument vanishes.

Write $\ell$ for the binary label map on Paulis. After cancellation of the lifted edge boundaries, on all centralizer triples
$$
                         b=\ell(S)+\ell(G)+e,
$$
where the error label $e$ is supported within $L_3+R_3$ of $B$ and reads the three inputs only there. Here $L_3=(3^3-1)R_0$. In particular $e=0$ on cleaned triples. Define $h_0$ by
$$
                        SG=e^{2\pi\mathrm i h_0}P_{\ell(S)+\ell(G)}.
$$
By (2), $h_0$ is a sum of normalized local terms, with radii at most $2R_3$ by centering each crossing at the shared site.

For every stabilizer triple, $W$ fixes the output code pointwise. By (1) and the nonzero projection of $|t\rangle$, $\langle t|\Pi'P_b|t\rangle\ne0$. Expanding $\Pi'$ gives $b\in S'(X)+\Gamma$, where $X$ here denotes the full vertex set. Thus $e$ also belongs to this sum. For each such $e$ choose Paulis $S_e,G_e$ with binary labels summing to $e$, the former an output stabilizer and the latter fixing $|t\rangle$ with label in $\Gamma$. Use identities for $e=0$. Consider the ordered product
$$
                    S\, S_e G_e\, G = e^{2\pi\mathrm i(h_0+h_e)}P_b .
$$
The extra phase $h_e$ depends only on inputs within $L_3+3R_3$ of $B$. In fact first multiply the two middle factors, getting a phase determined solely by $e$ times $P_e$. The remaining extra crossings in (2) are $\ell(S)_Z\cdot e_X$ and $e_Z\cdot\ell(G)_X$. The two individual labels of the middle factors may be nonlocal. These crossings see only their sum. Set $h_e=0$ if the error label lacks a decomposition. For all stabilizer triples,
$$
                               h-h_0=h_e
$$
because projection of both (1) and the ordered product applied to $|t\rangle$ gives exactly $\Pi'|t\rangle\ne0$.

Section 4 of [the monomial theorem](monomial.md) now applies to $h-h_0$, with initial scalar radius $R_4$, initial exceptional width $R_4$ and row radius $\rho$. The error reads row centers only through $L_3+3R_3+\rho\le2R_4$. Hence $h=h_0$ on triples vanishing through distance $2R_9$ from $B$. For these triples $e=0$, so $W|t\rangle=SG|t\rangle$ and $\Pi' W|t\rangle=\Pi'|t\rangle$. Unsupported basis vectors project to zero before and after $W$. Applying the argument to every supported basis vector proves that $W$ fixes the code. Cleaning and the logical Pauli argument at the end of [the monomial theorem](monomial.md) give the conclusion.

OpenAI Codex assisted with proof development and verification.
