# Research session · PC-91717

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:30:50 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4585.json) · PC-091717

Let $\Gamma$ denote partial transposition on Bob's system. A bipartite channel $\Lambda$ is allowed if $\Gamma_{\rm out}\circ\Lambda\circ\Gamma_{\rm in}$ is completely positive. These channels completely preserve positivity under partial transpose (PPT), including in the presence of ancillary systems.

Write $\Phi_2$ for the density operator of $(|00\rangle+|11\rangle)/\sqrt2$. For a finite-dimensional bipartite state $\rho$ put
$$
C(\rho)=\inf\left\{\limsup_{n\to\infty}\frac{k_n}{n}:
\left\|\Lambda_n(\Phi_2^{\otimes k_n})-\rho^{\otimes n}\right\|_1\longrightarrow0\right\}.
$$
The infimum is over nonnegative integers $k_n$ and allowed trace-preserving quantum channels $\Lambda_n$. There is no catalyst. The trace norm is taken on the entire output.

**For all finite-dimensional $\rho_{AB}$ and $\sigma_{A'B'}$, is $C(\rho\otimes\sigma)=C(\rho)+C(\sigma)$ across $AA':BB'$?**

## 2027-01-01 18:37:18 UTC · Literature search and source inspection

```text
PPT entanglement cost additivity Parentin Ganardi 2612.27193 vanishing error irreversibility antisymmetric states entanglement cost SDPs
site:github.com/OpenRSI-Foundation/physics-commons "PC-91717" solution
https://arxiv.org/abs/2612.27193
https://arxiv.org/abs/2608.20063
All about entanglement cost (https://arxiv.org/abs/2612.27193)
All about entanglement cost (https://arxiv.cnoctave.top/pdf/2612.27193#page=1)
All about entanglement cost (https://arxiv.cnoctave.top/pdf/2612.27193#page=27)
A new class of states of reversible entanglement manipulation under positive partial transpose operations (https://cpb.cpsjournals.org/article/2018/1962/cpb_27_11_110305.html)
All about entanglement cost (https://zga-arxiv.unionpdf.com/pdf/2612.27193#page=27)
Semidefinite Optimization for Quantum Information (https://opus.lib.uts.edu.au/bitstream/10453/127996/2/02whole.pdf#page=75)
Background  Improved SDP bound  Rains’ bound is not additive  Irreversibility  Conclusion (https://www.microsoft.com/en-us/research/wp-content/uploads/2017/09/2017-01-17-Session-IVA-Xin-Wang.pdf#page=16)
Semidefinite Optimization for Quantum Information (https://opus.lib.uts.edu.au/bitstream/10453/127996/2/02whole.pdf#page=71)
```

## 2027-01-01 19:17:07 UTC · Literature search and source inspection

```text
PPT asymptotic cost Parentin additivity states distillable entanglement flags dilution conditional
All about entanglement cost (https://arxiv.org/abs/2612.27193)
Entanglement Measures | Quantum Mechanics (https://qm.qft.org/quantum-information/entanglement-measures/)
A new class of states of reversible entanglement manipulation under positive partial transpose operations (https://cpb.cpsjournals.org/article/2018/1962/cpb_27_11_110305.html)
EntanglementDistillation_BBPSSW_EN (https://www.quair.group/software/pq/tutorials/locc/entanglementdistillation_bbpssw_en)
Nonadditivity of Rains' bound for distillable entanglement | Wang Research Group (https://www.quair.group/publication/journal-article/wang-2016-c/)
Nonadditivity of Rains' bound for distillable entanglement (https://journals.aps.org/pra/abstract/10.1103/PhysRevA.95.062322)
Nonadditivity of Rains' bound for distillable entanglement (https://opus.lib.uts.edu.au/handle/10453/109117)
Nonadditivity of Rains' bound for distillable entanglement | Xin Wang (https://www.xinwang.info/publication/content/publication/wang-2016-c/)
```

## 2027-01-01 19:20:10 UTC · Primary source terms

```text
https://arxiv.org/pdf/2612.27193
additivity, distillable
```

## 2027-01-01 19:29:09 UTC · Literature search and source inspection

```text
entanglement cost additivity equivalent flags mixtures locally orthogonal LOCC convex resource theory asymptotic spectrum supporting monotones common hyperplane
additive monotones asymptotic cost Strassen convex resource theory theorem catalytic duality additive minorant
https://arxiv.org/abs/2611.41528
Simplifying monotonicity conditions for entanglement measures (https://arxiv.org/abs/quant-ph/0412210)
Open-system dynamics of entanglement:a key issues review (https://eclass.uoa.gr/modules/document/file.php/PHYS253/%CE%95%CF%81%CE%B3%CE%B1%CF%83%CE%AF%CE%B5%CF%82%202026/aolita2015_opemqs_dynamics.pdf#page
Asymptotic Rank Speedup Theorems, Revisited (https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.36/LIPIcs.CCC.2026.36.html)
# Remarks on the equivalence of full additivity and monotonicity for the entanglement cost (https://arxiv.org/pdf/quant-ph/0702136#page=1)
Remarks on the equivalence of full additivity and monotonicity for the entanglement cost (https://arxiv.org/abs/quant-ph/0702136)
below eq. (20). Frequently, some authors also impose additional requirements for entanglement measures: (https://www.cpt.univ-mrs.fr/~verga/pdfs/Plenio-2005kx.pdf#page=9)
Semidefinite Optimization for Quantum Information (https://opus.lib.uts.edu.au/bitstream/10453/127996/2/02whole.pdf#page=46)
Entanglement Measures | Quantum Mechanics (https://qm.qft.org/quantum-information/entanglement-measures/)
```

## 2027-01-01 19:30:08 UTC · Reduction

```text
Use a dyadic mesh of flagged states and their tensor-product costs. Preserve a quantitative second difference while equalizing spectra by free ancillas and marginals by opposite-side classical keys.
```

## 2027-01-01 19:30:08 UTC · Manuscript and verification notes

## Quantitative statement

Write $\Delta(x,y)=C(x)+C(y)-C(x\otimes y)$ and $d(x,y)=\|x-y\|_1/2$. In any dimensions with a defect $D=\Delta(\rho,\sigma)>0$, there are fixed enlarged local dimensions such that for every even $N\ge2$ one can find commuting isospectral states $x,y$ in those dimensions, both with completely mixed marginals, and
$$
0<d(x,y)\le4/N,\qquad \Delta(x,y)\ge4D/N^2\ge Dd(x,y)^2/4.
$$
One may use a common eigenbasis independent of $N$. Thus full additivity is equivalent to a uniform $o(d^2)$ upper bound on the defect within this class in each fixed dimension. Even testing this within each fixed common basis suffices.

## Flag law using global error

After local padding to common dimensions put $T(p)=p|0\rangle\langle0|\otimes\rho+(1-p)|1\rangle\langle1|\otimes\sigma$, with Alice holding the flag. Local padding, discarding a free ancilla and reading and communicating flags are LOCC and hence allowed. Define $f(p)=C(T(p))$. For rational $p=k/l$,
$$
f(p)=C(\rho^{\otimes k}\otimes\sigma^{\otimes(l-k)})/l .
$$
To prepare $m$ copies, generate the iid flags locally and communicate them. Make $\lceil(m+m^{2/3}c)/l\rceil$ copies of the indicated block, where $c$ exceeds the reciprocal of each positive flag probability. Except with probability tending to zero both counts suffice. Permute and discard, using a fallback on failure. This adds at most twice the failure probability in trace norm, with only one total block preparation error. Conversely to obtain $m$ blocks use $\lceil lm+c(lm)^{2/3}\rceil$ copies of the flagged state and sort by the communicated flags. The same binomial estimate and trace contraction give the reverse inequality with vanishing global error. Endpoints follow by grouping. The same proof for two independent flag lists, or sorting their combined counts in both directions, gives
$$
C(T(p)\otimes T(q))=2 f((p+q)/2)
$$
for rational $p,q$. In the second proof the total count variance is $O(m)$, all placements are classical, and the slack covers each positive required proportion. No additivity between unlike blocks is used.

## Discrete curvature

Let $f_i=f(i/N)$, $m=N/2$ and $e_i=f_{i-1}+f_{i+1}-2f_i$. By the preceding identities $e_i$ is the defect for the two adjacent-to-$i$ flags and is nonnegative. Telescoping gives
$$
D=f_0+f_N-2f_m=\sum_{i=1}^{N-1}\min(i,N-i)e_i .
$$
The weights sum to $N^2/4$. Choose an index with $e_i\ge4D/N^2$, and call the corresponding states $a,b$. They commute and have distance $2/N$ because their blocks are identical apart from the probabilities.

## Matching the spectra and marginals

In a fixed simultaneous eigenbasis let $\lambda_a,\lambda_b$ denote their diagonal lists in that order. Append on Alice's side the local diagonal ancilla $\lambda_b$ to $a$ and $\lambda_a$ to $b$. This preserves both individual and joint costs by local reversibility on the specified inputs. The lists of global eigenvalues are now permutations of each other. The resulting states commute and their distance is at most $4/N$ by the triangle inequality and equality of classical and quantum distances in the common basis.

For any state on the resulting spaces of dimensions $d_A,d_B$, choose independent uniform Weyl keys $i,j$ for Alice and Bob. Apply $W_i\otimes W_j$ and put the classical key $i$ on Bob's side and $j$ on Alice's. Averaging over $i$ at fixed $j$ gives the completely mixed Alice marginal including her key. The reverse holds on Bob's side. Each key block is a common unitary conjugation of the input with identical weight. Thus commutation, equality of spectra and distance are preserved. Classical communication and inverse rotations decode exactly. This is a free encoding and decoding even for products of the two targets. Keys and the ancilla dimension depend only on the original dimensions. The original block eigenbasis can be fixed at all flag probabilities including zero, proving the basis assertion.

This reduction exploits curvature of a flagged cost curve. The flags idea has antecedents in the LOCC monotonicity literature. The fixed-dimension simultaneous constraints and the quadratic defect estimate here use only the operational preparation definition.

Checked block sorting for unequal rational weights including endpoints, the tent weights at N=2 and general even N, the factor two in trace distance, and that the keys reside opposite the masked registers. No reverse operation needs access to unobserved ensemble labels.

## 2027-01-01 19:30:54 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:31:00 UTC · Scope after checks

Equivalent restricted additivity problem and a quadratic local test in fixed dimension for the vanishing-error, global-output PPT cost.

Checked block sorting for unequal rational weights including endpoints, the tent weights at N=2 and general even N, the factor two in trace distance, and that the keys reside opposite the masked registers. No reverse operation needs access to unobserved ensemble labels.
