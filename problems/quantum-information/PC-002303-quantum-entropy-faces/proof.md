# Exact realizability on the two-dimensional faces of the three-party quantum entropy cone

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-002303

All logarithms are binary. Purify the three parties by a fourth. Thus the fourth singleton entropy is the given triple entropy and complementary pairs have identical entropies. Write $s_i$ for the four singleton entropies, $x_{ij}=I(i:j)$ for the six pair mutual informations, and $m$ for the tripartite mutual information on any triple. Purity makes $m$ independent of the triple.

**Theorem.** On every face of dimension at most two of the closed three-party entropy cone, the following criterion decides exact finite-dimensional realizability.

* If $m\ge0$, the point is always realizable. This also holds without the face restriction.
* If $m<0$, relabel the four systems $A,B,C,D$ so that all $x_{ij}$ except possibly $x_{AB}$ vanish. Put $c=-m/2$, $a=c+x_{AB}/2$. Then $s_A=s_B=a$ and $s_C=s_D=c$. Realizability is equivalent to
  $$2^c=d\in\mathbb Z,\qquad a\ge \begin{cases}2 &d=2,\\ \log d &d\ge3.\end{cases}$$

Consequently the nonzero points attained on the pairwise independent ray have singleton entropies precisely $\log d$ for integers $d\ge3$. On an adjacent two-dimensional face, $c=1$ can occur but needs a full extra bit on each of $A,B$. For instance $(a,c)=(3/2,1)$ is excluded and $(2,1)$ is attained. These tests concern exact realization by a single state. General higher-dimensional faces remain open.

## Which faces need testing?

For a pure four-party extension, expansion gives
$$2s_i=\sum_{j\ne i}x_{ij}-m,\qquad S(ij)=s_i+s_j-x_{ij}.$$
Together the seven parameters are invertible linear coordinates. Subadditivity and strong subadditivity give $x_{ij}\ge0$ and $x_{ij}\ge m$ since $I(i:j|k)=x_{ij}-m$. These suffice for the closed cone, as in [Pippenger](https://doi.org/10.1109/TIT.2003.809569) and [Christandl, Durhuus and Wolff, Sec. I](https://arxiv.org/abs/2306.00199). Here is a direct check. For $m\ge0$, a generalized GHZ state $\sum_i\sqrt{p_i}|iiii\rangle$ of probability entropy $m$ has all $x_{ij}=m$. Tensor pure bipartite states of entanglement $(x_{ij}-m)/2$ along the six pairs. Any finite nonnegative entropy can be produced by varying a probability vector continuously between a point mass and a sufficiently large uniform distribution. For $m<0$ use in the **closed cone** a multiple of a four-qutrit absolutely maximally entangled state, with $x=0$ and $m=-2\log 3$, and add bipartite states. For a direct closure argument interpolate between a pure product branch and a branch of $n$ copies of that qutrit state with weight $c/(n\log 3)$, using orthogonal local flags in a pure superposition. Each nontrivial entropy gains only a binary flag entropy tending to zero.

At $m<0$ the only active constraints are the vanishing $x_{ij}$. At least five are needed for a face of dimension at most two. Thus the stated labeling always exists. Conversely each of the six five-zero faces has independent coordinates $a\ge c\ge0$ and is two-dimensional.

## Quantization by the four crossing pairs

Use the product marginals on $AC,BD,AD,BC$, equivalent to their zero mutual informations. Restrict each singleton to its support. In local eigenbases of the singleton density matrices, let $\alpha_i,\beta_j,\gamma_k,\delta_l$ denote their positive eigenvalues. Every nonzero amplitude $\psi_{ijkl}$ satisfies
$$\alpha_i\gamma_k=\beta_j\delta_l,\qquad \alpha_i\delta_l=\beta_j\gamma_k.$$
Indeed the Schmidt identity $(\rho_X\otimes I)|\psi\rangle=(I\otimes\rho_{\bar X})|\psi\rangle$ applies to each crossing bipartition. Hence $\alpha_i=\beta_j$ and $\gamma_k=\delta_l$ on the support of the amplitudes.

The fifth product marginal $CD$ assigns positive probability to **every** $(k,l)$. Thus all $\gamma_k$ and $\delta_l$ agree, and both marginals are uniform on the same rank $d$. This proves $c=\log d$. Additionally $\rho_A,\rho_B$ have the same spectrum because the total mass at any eigenvalue $t$ equals $t$ times its multiplicity on each side.

For $d\ge3$, the necessary $a\ge c$ suffices. Take an absolutely maximally entangled state on four $d$-level parties and tensor an $AB$ pure state of entanglement $a-c$. Existence for $d\ne 6$ in this range follows from the classical pair of orthogonal Latin squares construction, with basis strings given by row, column and the two entries. For $d=6$ use [Rather et al.](https://arxiv.org/abs/2104.05122).

## The extra bit when the independent pair consists of qubits

Suppose $d=2$. For each eigenvalue $t$ of $\rho_A$ let $r$ be its multiplicity and project $A$ and $B$ onto their matching eigenspaces. The component has squared norm $rt$. The normalized component $\phi_t$ has $AC,AD$ marginals both $I_{2r}/(2r)$, since projecting $A$ alone gives the same vector and both original marginals are products. Hence the $2r$ by $2r$ matrix
$$U_{ki,lj}=\sqrt{2r}\,(\phi_t)_{ijkl}$$
and its partial transpose on the qubit indices $k,l$ are unitary.

We use the qubit block-diagonalization property of [Deschamps, Nechita and Pellegrini, Prop. 7.2](https://arxiv.org/abs/1509.06543). For convenience, here is a direct argument. Write $U$ in qubit blocks $\left(\begin{smallmatrix} X&Y\\ Z&W\end{smallmatrix}\right)$ and use common left and right basis changes of all four blocks to take $X$ diagonal nonnegative. The two unitarities give
$$YY^\dagger=Y^\dagger Y=ZZ^\dagger=Z^\dagger Z=I-X^2,\qquad WW^\dagger=W^\dagger W=X^2.$$
Thus all blocks preserve each eigenspace $X=uI$. If $0<u<1$, writing $Y=\sqrt{1-u^2}V$, $Z=\sqrt{1-u^2}T$ gives unitaries $V,T$ with $W=-uTV=-uVT$ by the two off-diagonal identities. They diagonalize simultaneously. If $u=1$, only $W$ remains to diagonalize. If $u=0$ the two unitary blocks $Y,Z$ admit simultaneous left and right diagonalization by first making $Y=I$. This gives a common two-sided diagonalization.

In the resulting bases of $A,B$, the vector $\phi_t$ is supported on the $r$ matching basis pairs $|ii\rangle_{AB}$, so its $CD$ marginal has rank at most $r$. Distinct $t$ sectors are orthogonal on $AB$. If $P_t$ supports this marginal with minimal rank, then
$$rt\ \le\ \operatorname{Tr}(P_t\rho_{CD})=\operatorname{rank}(P_t)/4\ \le\ r/4.$$
Thus **every eigenvalue of $\rho_A$ is at most $1/4$**, giving $a\ge2$ even for arbitrarily large ambient dimensions.

Conversely take $\frac12\sum_{i=0}^3 |ii\rangle_{AB}|\mathrm{Bell}_i\rangle_{CD}$ with an orthonormal Bell basis. Tracing either control gives identical maximally mixed qubit marginals conditional on each label, and the Bell mixture on $CD$ is uniform. This realizes $a=2,c=1$. Tensoring any further pure $AB$ pair supplies all $a\ge2$. Tracing the chosen purifier in each construction returns the given three-party vector.

## Comparison and scope

[Tip of the Quantum Entropy Cone](https://arxiv.org/abs/2306.00199) excludes a neighborhood of the apex under its independence hypotheses by an entropy-sum bound. The five-zero test gives necessary and sufficient conditions on whole two-dimensional faces, including gaps arbitrarily far from the apex. The earlier positive-$m$ construction and the qubit unitary classification are inputs or background. The general boundary question for $N\ge3$ is unresolved by this result.
