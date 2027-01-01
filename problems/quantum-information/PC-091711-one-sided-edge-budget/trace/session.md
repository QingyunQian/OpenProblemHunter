# Research session · PC-91711

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 18:48:39 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4585.json) · PC-091711

Let $A=A_1\cdots A_m$ and $B=B_1\cdots B_n$ be registers of qubits, with arbitrary positive integers $m,n$. For a pure state $|\psi\rangle_{AB}$ write $E=S(\rho_A)$, using base-two von Neumann entropy. Write $e_{ij}=E_F(\rho_{A_iB_j})$, where the entanglement of formation $E_F$ is the minimum average one-party entropy over all pure-state decompositions of the indicated pair.

For binary entropy $h_2(x)=-x\log_2 x-(1-x)\log_2(1-x)$ set
$$
\alpha_W=\frac{\ln 2}{-\ln h_2((2-\sqrt2)/4)}\simeq1.3608.
$$
**Does every such pure state satisfy**
$$
\sum_{i=1}^m\sum_{j=1}^n e_{ij}^{\alpha_W}
\ \le\ \lfloor E\rfloor+(E-\lfloor E\rfloor)^{\alpha_W}\ ?
$$

## 2027-01-01 18:35:03 UTC · Literature search and source inspection

```text
Dong sharp four qubit entanglement formation bipartitions 2612.28570 one excitation multiqubit conjecture PC-91711 | Coffman Kundu Wootters Osborne Verstraete generalized monogamy inequality multiqubit arxiv
https://arxiv.org/abs/2612.28570
https://arxiv.org/abs/quant-ph/9709029
https://arxiv.org/abs/quant-ph/0502176

```

## 2027-01-01 18:35:48 UTC · Support reduction, first pass

```text
Project all but one site on A in a fixed product basis. Each surviving fibre gives a pure qubit-versus-B problem. Noise from isolated words is separable. For a vacuum plus one-excitation support there is only one two-word fibre per coordinate. Test whether the Gram determinants of these fibres, rather than the marginal entropies, admit a common budget.
```

## 2027-01-01 18:35:50 UTC · Literature search and source inspection

```text
"α" Dong 2612.28570 multiqubit entropy inequality "four-qubit" conjecture solution sharp bipartitions
"Resolution of the Strong Monogamy Conjecture" 25719890
"PC-91711" quantum
https://arxiv.org/abs/quant-ph/0502176
https://arxiv.org/abs/quant-ph/9709029
https://arxiv.org/abs/2612.28570
Revealing Entanglement Across Multiqubit Bipartitions with Two-Qubit Measurements (https://arxiv.org/abs/2612.28570)
Revealing Entanglement Across Multiqubit Bipartitions with Two-Qubit Measurements (https://zga-arxiv.unionpdf.com/pdf/2612.28570#page=1)
[quant-ph/0502176] General Monogamy Inequality for Bipartite Qubit Entanglement (https://arxiv.org/abs/quant-ph/0502176)
[quant-ph/9709029] Entanglement of Formation of an Arbitrary State of Two Qubits (https://arxiv.org/abs/quant-ph/9709029)
[2612.28570] Revealing Entanglement Across Multiqubit Bipartitions with Two-Qubit Measurements (https://arxiv.org/abs/2612.28570)
```

## 2027-01-01 18:36:09 UTC · Generalization and bound

```text
Each coordinate contributes at most twice the sum of square roots of principal two by two Gram minors in Euclidean concurrence norm. With unique edge directions the squared cost is bounded by twice linear entropy. The cube is bipartite, so this sum is at most one as well. Check the scalar step using a single-excitation test of Dong et al., without a new calculus claim.
```

## 2027-01-01 18:39:52 UTC · Manuscript and verification notes

## A test on just one marginal

Let $p=\alpha_W$ and $F(t)=h_2((1-\sqrt{1-t})/2)$ for $0\le t\le1$. In any product basis on A write
$$
 |\psi\rangle=\sum_x |x\rangle |b_x\rangle,\qquad
 w_x=\langle b_x|b_x\rangle,\quad
 D_{xy}=w_x w_y-|\langle b_x|b_y\rangle|^2.
$$
Use the nonzero words as vertices. Join words at Hamming distance one and denote the edges in direction $i$ by $H_i$. Define
$$
 B=4\sum_i\left(\sum_{\{x,y\}\in H_i}\sqrt{D_{xy}}\right)^2,\qquad
 P=\operatorname{Tr}\rho_A^2.
$$

**Theorem.** Whenever $B\le1$, the left side in the question is at most $F(B)^p$. In particular the conjecture holds if $B\le\min(1,2(1-P))$. It holds automatically if each $H_i$ has at most one edge. The exponent is sharp even on that subclass.

## Proof

For fixed $i$, trace the other A sites in that basis. Each outcome either gives a product of the remaining A bit with B, or gives the unnormalized pure state $|0\rangle b_x+|1\rangle b_y$ with squared norm $s=w_x+w_y$. In the latter case the normalized qubit determinant is $D_{xy}/s^2$. By the multiqubit concurrence inequality of [Osborne and Verstraete](https://arxiv.org/abs/quant-ph/0502176), the Euclidean norm of the vector of concurrences with the B sites in this outcome is at most $2\sqrt{D_{xy}}/s$. Convexity of concurrence in each marginal and the triangle inequality cancel the outcome normalization. Thus, writing $C_{ij}$ for each actual two-qubit concurrence,
$$
 \Big(\sum_j C_{ij}^2\Big)^{1/2}
 \le 2\sum_{H_i}\sqrt{D_{xy}}.
$$
In particular $T=\sum_{ij} C_{ij}^2\le B$.

Here is why the scalar sharp-exponent inequality needed next follows from the *one-qubit* theorem of [Dong et al.](https://arxiv.org/abs/2612.28570). For nonnegative $t_l$ of sum $t\le1$, choose $u=(1+\sqrt{1-t})/2$. The single-excitation state with amplitudes $\sqrt u$ at the central site and $\sqrt{t_l/(4u)}$ at each leaf is normalized. The central entropy is $F(t)$. Each central-leaf reduction is the mixture of a one-excitation vector and vacuum, with concurrence $\sqrt{t_l}$ by the [two-qubit formula](https://arxiv.org/abs/quant-ph/9709029). The theorem gives $\sum_l F(t_l)^p\le F(t)^p$. Applying it to the pair list proves the first assertion by monotonicity.

If $E\ge1$, a bound of one suffices. If $E<1$ then $P>1/2$ by Jensen, and the largest eigenvalue $1-q$ of $\rho_A$ exceeds $1/2$. For $q=0$ the state is product. Otherwise normalize the remaining eigenvalues to a distribution $r$ and put $\delta=q^2(1-\sum r_i^2)$. Then
$$
 2(1-P)=4q(1-q)+2\delta,\qquad E=h_2(q)+qH_2(r)
$$
where $H_2$ denotes Shannon entropy in bits. The derivative $F'(t)=\operatorname{atanh}(\sqrt{1-t})/(2\ln(2)\sqrt{1-t})$ decreases with $t$. Therefore
$$
 F(2(1-P))-h_2(q)
 \le\frac{\delta\ln((1-q)/q)}{2(1-2q)\ln2}
 \le\frac{\delta}{2q\ln2}
 \le qH_2(r).
$$
The last two steps use $\ln x\le x-1$ and $-\ln x\ge1-x$. This proves the entropy comparison without assuming rank two.

For unique directions $B=4\sum_{H_i,\,i}D_{xy}$. The sum of all unordered principal minors is $(1-P)/2$. Also the cube is bipartite, so the edge sum is bounded by the product of total even and odd word weights, at most $1/4$. These give the two required bounds simultaneously.

## Range and checks on the criterion

The vacuum and all one-excitation A words work with completely arbitrary B vectors. Choosing independent orthogonal B labels of equal weight for those words gives rank $m+1$. Small perturbations of the vectors preserve the rank. The three-site one-excitation state used in the scalar argument at $u=1/2$, $t_1=t_2=1/2$ attains equality and violates every smaller positive exponent.

With repeated directions, let $U$ be the sum of $D$ over all unordered nonedges. The test $B\le2(1-P)$ is exactly
$$
 2\sum_i\sum_{e<f\in H_i}\sqrt{D_eD_f}\le U .
$$
Thus a strictly positive nonedge margin and $B<1$ allow small arbitrary perturbations adding new support words, by continuity on the whole cube with zero-weight words included. For example, the uniform orthogonal-label star with $m\ge2$ has $B=4m/(m+1)^2<1$ and positive leaf-leaf nonedge sum. This gives open sets even of full-rank marginals when B is large enough. The test can fail for several independent Bell pairs, since summing edge amplitudes in a repeated direction need not leave a unit total budget.

Analytic checks. Outcome weights cancel before the triangle inequality. The eigenvalue estimate uses Shannon entropy in bits. The equality example gives 2 F(1/2)^p = 1. The orthogonal-label example has purity 1/(m+1).

## 2027-01-01 18:48:44 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 18:48:58 UTC · Scope after checks

The conjectured exponent for a class of cuts of unbounded size and Schmidt rank, with an explicit sufficient test for general pure states.

Analytic checks. Outcome weights cancel before the triangle inequality. The eigenvalue estimate uses Shannon entropy in bits. The equality example gives 2 F(1/2)^p = 1. The orthogonal-label example has purity 1/(m+1).
