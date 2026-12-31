# PC-91613 · A logarithmically longer dimension-independent window for absolute undistillability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a dimension-independent bound on the eigenvalue ratio rule out entanglement distillation after any global unitary?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091613/)

**Partial result**

A ratio at most 1 + ε guarantees absolute k-undistillability whenever (1 + ε)^k ≤ (2/3)√⌊(1 + ε)/ε⌋. Thus any distillation at small ε needs more than [log(1/ε) − log(9/4)]/(2 log(1 + ε)) copies. The proof allows different states, local dimensions and global unitaries at the different sites. The key estimate bounds the sum of squared negativities of an encoded qubit with arbitrary disjoint blocks.

The sufficient window diverges as ε tends to zero. It does not establish an ε valid simultaneously for all k. It improves direct spectral comparison by a logarithmic factor in copy count for unrestricted spectra. The all-copy results with extra dimension or spectral-shape constraints address a different parameter regime.

## Result

Use natural logarithms. For $\epsilon>0$ put $h=\lfloor(1+\epsilon)/\epsilon\rfloor$. If
$$
 \boxed{\quad (1+\epsilon)^k\le\frac23\sqrt h\quad} \tag{1}
$$
then the required inequality holds at $k$ copies for **all** spectra with eigenvalue ratio at most $1+\epsilon$, all local dimensions and all global eigenbases. The result holds also at every smaller copy count. In particular at small $\epsilon$ any violating number of copies must satisfy
$$
 k>\frac{\log(1/\epsilon)-\log(9/4)}{2\log(1+\epsilon)}
$$
because $h\ge1/\epsilon$. At fixed large $k$ one may take $\epsilon=(\log k-\log\log k-1)/(2k)$, as follows from $\log(1+\epsilon)\le\epsilon$ and $h\ge1/\epsilon$.

For comparison, direct spectral comparison at the grouped dimension using the one-copy threshold in [1] gives $(1+\epsilon)^k\le3$. The logarithmic gain in the guaranteed length of the window uses the tensor structure. The all-copy conditions in [1,2] have additional hypotheses on dimensions or spectra. No restriction is placed here on multiplicities or on how many eigenvalues deviate from the minimum.

## A qubit shared among disjoint fragments

For a normalized state $\tau$ on a qubit $R$ and any finite system $C$, put
$$
 \mathcal N(R:C)_\tau=\tfrac12(\|\tau^{\Gamma_C}\|_1-1).
$$
This is the sum of the absolute values of the negative eigenvalues, equivalently the maximum of $-\operatorname{Tr}(X\tau^{\Gamma_C})$ over effects $0\le X\le I$. It is convex. It cannot increase upon discarding part of either party, since the corresponding partial trace commutes with the partial transpose on the retained subsystem and is trace-norm contractive on Hermitian matrices. Local isometries preserve it.

**Lemma.** In any joint state on $R C_1\cdots C_h$, with $R$ a qubit and $C_j$ arbitrary disjoint fragments,
$$
 \sum_{j=1}^h \mathcal N(R:C_j)^2\le
       \frac94(1-|r_0|^2), \tag{2}
$$
where $r_0$ is the initial Bloch vector of $R$. Trivial fragments are allowed.

To prove this, first consider a state $\tau$ on $RC$ with qubit Bloch vector $r$. For the three Pauli matrices put
$$
 D_i=\operatorname{Tr}_R[(\sigma_i\otimes I)\tau]-r_i\tau_C,\qquad
 \tau-\tau_R\otimes\tau_C=\tfrac12\sum_{i=1}^3\sigma_i\otimes D_i.
$$
Each $D_i$ is traceless Hermitian. The product term remains positive under transposition, so the triangle inequality and $\|\sigma_i\|_1=2$ give
$$
 \mathcal N(R:C)_\tau\le\tfrac12\sum_i\|D_i\|_1
 \le\tfrac32\max_i\|D_i\|_1.
$$
Choose a maximizing index and measure on $C$ the two spectral projections for the positive and nonpositive parts of $D_i$. Write $p_z,r_z$ for the probabilities and posterior Bloch vectors. Then
$$
 \sum_z p_z |(r_z)_i-r_i|=\|D_i\|_1.
$$
Indeed the signed weighted difference is the trace of $D_i$ against that projection. Since the mean posterior vector is $r$, the increase in mean squared Bloch length obeys
$$
 \sum_z p_z |r_z|^2-|r|^2
 =\sum_z p_z|r_z-r|^2\ge\|D_i\|_1^2
 \ge\tfrac49\mathcal N(R:C)_\tau^2. \tag{3}
$$

Apply this calculation to the fragments successively, choosing each measurement conditionally on previous outcomes. The average state of $R C_j$ immediately before step $j$ is its original marginal, since all earlier measurements acted only on other fragments and all outcomes are retained. By convexity of negativity and Jensen's inequality, the expected conditional squared negativity is at least the square for the original marginal. Sum (3). The mean squared Bloch length never exceeds one, proving (2). This is an auxiliary argument on the test vector, with no assumption on a distillation protocol. It uses the general disjoint-fragment idea of [3].

## Grouped Schmidt rank and random subsets

In fact let $\sigma_i$ be possibly different positive definite operators on $A_iB_i$, with smallest eigenvalue $a_i$ and ratio at most $1+\epsilon_i$ for $0<\epsilon_i\le\epsilon$. They may already include arbitrary joint unitary conjugations. Write
$$
 \frac{\sigma_i}{a_i}=I+\epsilon_i X_i,\qquad
 0\le X_i\le I,\qquad p_i=\frac{\epsilon_i}{1+\epsilon_i}.
$$
Let $S$ contain each site independently with probability $p_i$. With $X_S=\bigotimes_{i\in S}X_i$ and the empty product equal to one,
$$
 \bigotimes_i\frac{\sigma_i}{a_i(1+\epsilon_i)}
   =\mathbb E_S[X_S\otimes I_{S^c}].
$$
All paired systems are regrouped into Alice and Bob. Let $v$ be a unit vector of Schmidt rank at most two across this **grouped** cut. Write $\tau_S$ for the reduced state of $|v\rangle\langle v|$ on $A_SB_S$. Moving the partial transpose across the trace, the contribution of a nonempty $S$ to the expectation against $v$ is
$$
 \operatorname{Tr}(X_S\tau_S^{\Gamma_{B_S}})\ge
       -\mathcal N(A_S:B_S)_{\tau_S}.
$$
The empty subset contributes exactly one.

The entire support on Alice's side of $v$ fits in a qubit $R$ by Schmidt rank. More precisely $v=(V\otimes I)w$ for an isometry $V:R\to\bigotimes_i A_i$ and a unit vector $w$ on $R\otimes\bigotimes_iB_i$. If Alice has dimension one the result is immediate. By applying $V$ and discarding the unused Alice sites,
$$
 \mathcal N(A_S:B_S)_{\tau_S}\le\mathcal N(R:B_S)_w .
$$
In particular no tensor factorization of Alice's Schmidt vectors is needed.

Independently for each $i$, assign site $i$ one of $h$ colors, each with probability $p_i$, or leave it unassigned with probability $1-hp_i\ge0$. Every color class $S_j$ has exactly the desired subset law, and all classes are disjoint. Apply (2) to the Bob fragments of these classes, discarding the unassigned systems. Taking expectations and using Cauchy–Schwarz yields
$$
 h\,\mathbb E_S\mathcal N(R:B_S)_w^2\le9/4,\qquad
 \mathbb E_S\mathcal N(R:B_S)_w\le\frac{3}{2\sqrt h}.
$$
The negativity of an empty fragment is zero. The expectation of the partially transposed normalized product against $v$ is therefore at least
$$
 \Pr(S=\varnothing)-\frac3{2\sqrt h}
 =\prod_i(1+\epsilon_i)^{-1}-\frac3{2\sqrt h}. \tag{4}
$$
This proves the sufficient condition $\prod_i(1+\epsilon_i)\le(2/3)\sqrt h$. Restoring the positive scalar normalization and taking all $\sigma_i=U\rho U^\dagger$ proves (1).

The dependence on $k$ in (1) still prevents taking a single positive $\epsilon$ for all copy counts. The full uniformity question remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091613/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866)

[1] [Proposal #15866](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866), Johnston and Lovitz, [Entangled states that remain undistillable under every global unitary](https://arxiv.org/abs/2612.34897), and [problem review #16455](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455).

[2] Soga, [filtered-resource bounds #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151). Cao, [Schatten-four criterion #16547](https://github.com/OpenRSI-Foundation/physics-commons/issues/16547) and [fixed materials](https://github.com/gitchw/physics-commons-contributions/tree/4b5a23b8c6d1cab95890073533daee820cf6baab/pc91613).

[3] Qi and Ranard, [Emergent classicality in general multipartite states and channels, v3](https://arxiv.org/abs/2001.01507v3), and [Brandão, Piani and Horodecki](https://arxiv.org/abs/1310.8640), for the preceding ideas of emergent classicality of disjoint fragments and adaptive information extraction. The specific qubit bound used here is proved below.

## Prior work on this problem

[Review #16455](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455) stresses grouped Schmidt rank. [Soga #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151) studies filtered resources and [Cao #16547](https://github.com/OpenRSI-Foundation/physics-commons/issues/16547) proves a Schatten-four criterion for all copies. This proof gives a longer finite-copy guarantee with no multiplicity or dimension restriction. It does not replace those all-copy results.
