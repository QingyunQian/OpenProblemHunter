# A terminating Bell-locality reduction on perfectly correlated support faces

Qingyun Qian and Huai-Ming Yu

## A face reduction

Take any number of parties. Suppose two, called Alice and Bob, have orthogonal local decompositions with projectors $P_i,Q_i$ with the same finite label set. Write $R_i=P_i\otimes Q_i\otimes I_{\rm rest}$. Suppose
$$
 \rho=(\sum_iR_i)\rho(\sum_iR_i).
$$
This is equivalent to zero probability for unequal labels, by positivity. Ignore labels of zero probability. Let $\rho_i=R_i\rho R_i/\mathrm{Tr}(R_i\rho)$. Then $\rho$ is Bell local in PC-5551 exactly when
$$
 R_i\rho R_j=0\quad(i\ne j),\qquad
 \rho_i\text{ is Bell local for all populated }i .
$$
Here the smaller experiments use the compressed local spaces. There is no restriction on the internal ranks or on the spectator parties.

**Diagonal sectors.** Sufficiency follows by a shared draw of the label and compression of each POVM into the corresponding local subspace. For necessity take any finite lists for one sector. Extend Alice and Bob's effects by direct sums, recording the sector label in each output, with arbitrary valid measurements elsewhere. In a local decomposition refine the two parties' responses to deterministic tables by private randomness. Since there are finitely many setting pairs, almost every table gives identical labels for *every* pair, so the label is constant on the table. The variables with a given label supply a local decomposition for the corresponding sector, including all spectator responses. This argument uses perfect correlations for all pairs of settings.

**Coherences.** Suppose $R_i\rho R_j\ne0$. Some tensor product of rank-one projector effects on the spectator parties leaves a nonzero matrix element $c$ between $|a_i b_i\rangle$ and $|a_j b_j\rangle$ of the unnormalized two-party state $\tau$. Indeed product vectors span the sector spaces, and products of rank-one projectors span the spectator matrix space by polarization. For algebraic input one can take basis vectors and the normalized real and imaginary pair sums for the spectator tests. Use the event $E$ in which these single binary settings all report the specified effect, or the certain event with no spectators. Set $p=\mathrm{Tr}\,\tau$. All label constraints still hold.

Assign a common binary sign to each label, positive at $i$ and negative at $j$. Let $Z_A,Z_B$ be the resulting reflections. Let $X_A,X_B$ swap the selected two vectors on the respective sides and vanish on their orthogonal complements. Choose the phase so $\mathrm{Tr}(\tau X_A\otimes X_B)=2|c|$ (the other cross-label basis pairs have zero support). Take Alice's two observables $Z_A,X_A$ and Bob's $(Z_B\pm tX_B)/\sqrt{1+t^2}$ for $t>0$. These are contractions since the swaps anticommute with the sign operators. They give binary POVMs, including fair outcomes on any zero eigenspaces.

For every local model the linear inequality
$$
 \langle 1_E[A_0(B_0+B_1)+A_1(B_0-B_1)]\rangle
 \le 2\Pr(E)
$$
holds by the deterministic CHSH bound with a common spectator factor. The left side uses the four separate joint distributions. All other outcomes have coefficient zero and no frequencies are renormalized. Quantum theory gives $2(p+2t|c|)/\sqrt{1+t^2}$. At $t=2|c|/p$ the excess is $2(\sqrt{p^2+4|c|^2}-p)>0$. This proves necessity and gives a finite witness. A local state of this form with at least two populated labels is on the boundary relative to state space. Choose unit eigenvectors of positive eigenvalues in two sectors and add an arbitrarily small Hermitian off-diagonal between them. Positivity holds below the geometric mean of their eigenvalues, and the perturbed state violates the inequality for suitable choices of tests.

## A canonical decision reduction with a bounded menu

**What is being claimed.** We withdraw the claim of a larger increasing-cutoff decision domain. [Błasiak et al., Definition 2 and Theorem 1](https://arxiv.org/abs/2012.07285) already explain the safe conditioning in the diagonal-sector step. The [LOSR characterization of Gutoski, Proposition 3](https://arxiv.org/abs/0805.2209) and [Zhang and Chitambar, Proposition 2](https://arxiv.org/abs/2309.09960) permit direct testing of the local resource hull used below. Instead we give a decision **reduction** with two quantitative guarantees. Exhaustive diagonal splitting has a choice-independent terminal decomposition, recoverable without searching over trees. A nonlocal leaf with at most $M$ settings and $K$ outcomes per party gives a root violation with at most $M$ settings and $K+1$ outcomes per party, regardless of the depth and number of different flag pairs. We give an explicit linear penalty also valid on behaviors without perfect flags.

### 1. Extracting the decomposition

At every node trim kernels of the single-party reduced states. With the node density matrix $\rho$, solve for each pair $a,b$ the real linear system in Hermitian matrices
$$
 (X_a-Y_b)\rho=0,\qquad [X_a,\rho]=[Y_b,\rho]=0 .
$$
Subscripts denote extension by identities. Scalar solutions are trivial. Any nontrivial solution yields a binary diagonal split by taking a spectral cut between consecutive distinct eigenvalues. Indeed $X_a$ and $Y_b$ commute with each other and agree on the support, hence so do their spectral cuts. Both children have positive weight by the local trimming. Conversely the projections of every diagonal shared split solve the system. Trim again and repeat. A leaf without such a split is called terminal here. It may still have a *coherent* shared label.

**Order independence.** At one node consider any two available splits. All their projectors preserve its support. For two projections acting on a common party, replace the first, on this support, by its equal partner on another party. This commutes with the second, and the replacement is valid in either order because the support is invariant. Their commutator thus kills the support. Since the commutator acts locally and that marginal is faithful, it vanishes on the trimmed local space (take the expected squared norm). Other legs commute directly. Consequently each split after the other realizes the same nonzero intersections, dropping any deterministic split. Trimming a child does not change this conclusion: each remaining local projector commutes with the child marginal by partial trace. The intersection states are the same compressions in either order, with the same weights and intrinsic local supports.

Rank strictly decreases along either branch, and child ranks sum to the parent rank. The common-refinement property therefore implies uniqueness by induction on rank. Compare any two first choices by refining each through their intersections, then invoke uniqueness in the children. This includes new splits appearing only after restriction. In the original ambient spaces the weighted terminal states agree up to ordering. There are at most $r$ leaves for input rank $r$, with at most $(2r-1)\binom n2$ pairwise linear solves and at most $r-1$ binary cuts. The local support projections and spectral cuts use algebraic linear algebra. This operation count does not bound the bit cost of field extensions.

### 2. One extra output for a whole path

Fix a positive-weight path to a terminal state. Extend each leaf POVM by a single failure effect at each party, the orthogonal complement of its final nested local subspace. There is just one POVM per requested setting on the original input. All-success probabilities equal the leaf probabilities times the path weight. **Exactly one failure has probability zero** for every setting tuple. Indeed any component outside the path has a first divergence where both members of the split occupy the other sector. Both are orthogonal to their final path spaces. This uses the diagonal decomposition, and works even when different pairs choose successive branches.

For an explicit lift write a leaf inequality as $L(p)\le 0$ by putting its constant into probabilities of one setting tuple. Write $p_s$ for the unnormalized all-success subtable, $E$ for the sum over setting tuples of the probabilities of exactly one failure, and $B$ for the sum over tuples of the largest positive coefficient at that tuple (zero if none). Every local behavior obeys
$$
 L(p_s)-BE\le0.
$$
A deterministic table with no successful tuple contributes zero to $L$. One with all tuples successful obeys the leaf bound. Otherwise, from a successful tuple change a single party to a failing setting, which exists because some tuple fails. This gives exactly one failure, hence $E\ge1$, while $L(p_s)\le B$. Convexity proves the claim. The quantum path construction has $E=0$ and scales any strict violation by its positive path weight. This argument uses ordinary recorded outcomes, including failures, and no renormalization of observed data.

### 3. Decision consequence

Fix $n$, a local dimension cap $d_0$ and a finite menu $(M,K)$ with both entries at least two. Accept the following decidable promise on **arbitrarily large** inputs. Every terminal state has trimmed local dimensions at most $d_0$ and is either in the local hull below or nonlocal within that menu. All terminal tests have bounded dimensions even when the input dimensions and ranks grow. At each leaf decide hull membership by the polynomial test below and menu nonlocality by existential POVM constraints and nonmembership in the convex hull of the finitely many deterministic tables, using real closed field elimination. Algebraic coefficients and the faithful support reductions make this exact. Report outside promise if any leaf fails both tests or exceeds the cap. On promise report local iff every leaf is local. The rule includes local boundary states. A coherent split at a terminal already supplies the binary violation above.

This uses at most $r$ bounded-dimension classification problems after the linear and spectral work. It also supplies a uniform root witness budget $(M,K+1)$ whenever the answer is nonlocal on promise. For a concrete scaling family let two parties carry $s$ mutually orthogonal matched qubit sectors with positive rational weights and arbitrary two-qubit inputs in the leaf promise. One can rotate each full local space by an unknown algebraic unitary. There is a valid split isolating the sectors, so any exhaustive choice ends within dimension two. For example the sectors may be full-rank local Werner pairs or pure entangled pairs with a binary CHSH violation. This requires no supplied flag basis or global Choi search. A direct test of root hull membership and enumeration can give the same yes/no answer on that family. The quantitative reduction, confluence and explicit finite lift are the additional claims. No general termination theorem outside the promise follows.

## Scope of prior implications and terminal resource test

We retract the suggestion that either the coherence implication or increasing the witness-size cutoff on the original promise gives a new decision procedure. The nonzero shield-matrix argument of [Augusiak et al., Eqs. 4–7](https://arxiv.org/pdf/0911.3274) gives a nonzero matrix element on product vectors. Group two labels, pad unequal sectors with zeros, and restrict to the two selected branches. The arbitrary populations are covered by [Zhao et al., Section II, Eq. 8](https://arxiv.org/pdf/1107.5217). Keeping the spectator outputs in the inequality is the lifting of [Pironio, Section IV.1, Eq. 16](https://arxiv.org/pdf/quant-ph/0503179). The explicit witness above is a synthesis of these steps. The arbitrary-rank test also treats the **diagonal** blocks: perfect agreement forces deterministic shared flags, so every populated block has a local model if the whole state does, and local blocks combine by a classical flag. This yields a recursive reduction with no assumption of a classical flag at the other parties.

On a tree with only separable or finitely nonlocal terminal states, a local root must have exclusively separable leaves and hence be fully separable. Exact separability testing by quantifier elimination, as in [Ioannou, Section 2.1.1](https://arxiv.org/pdf/quant-ph/0603199), and enumeration of finite Bell violations already decide that promise. Below we specify the local terminal test used in the reduction.

**Additional local certificates.** Admit the two-qubit singlet Werner state $W_v=v|\psi^-\rangle\langle\psi^-|+(1-v)I/4$ for $0\le v\le2/5$. The interval lies within the all-POVM bound in [Designolle et al., Eq. 6](https://arxiv.org/pdf/2302.04721). More generally accept convex mixtures of product-channel images of one such pair on any two parties with product ancillary states on the remaining parties. Ordinary trace-preserving local channels are essential. Their adjoints send every finite POVM to a POVM, preserving Bell locality. Convexity preserves it too. We do not tensor multiple Werner resources.

For output dimension $D$ in total, at most $D^2$ terms are needed by the affine dimension bound. For each term choose the pair from a finite list. Quantify over $v$, positive semidefinite Choi matrices with output partial trace equal to identity, local spectator density matrices, and simplex weights. These are bounded-size polynomial constraints for each fixed dimension. Thus the recursive test with these additional local leaves is still semialgebraic at every cutoff and halts on the enlarged promise. No uniform cutoff for all states is inferred.

**Example on the local boundary.** Give both parties a direct sum of a qubit and one extra vector $|2\rangle$. The state
$$
 \rho_p=pW_{2/5}\oplus(1-p)|22\rangle\langle22|,\qquad 0<p<1,
$$
has zero weight on the mismatched sectors. It is local by the two certificates, yet its partial transpose has eigenvalue $-p/20$. It is therefore outside the earlier halting promise. The unit product vector $|00\rangle$ has eigenvalue $3p/20$. Adding $\epsilon(|00\rangle\langle22|+|22\rangle\langle00|)$ preserves positivity exactly for $|\epsilon|\le\sqrt{3p(1-p)/20}$ by the two-dimensional minor. Every nonzero permitted perturbation violates the lifted witness above. Trace distance from the local boundary point is exactly $|\epsilon|$. This gives algebraic entangled local boundary instances of the enlarged algorithm, even arbitrarily close to nonlocal instances.

## Sources

- [Błasiak et al., all-but-one criterion](https://arxiv.org/abs/2012.07285)
- [Gutoski, Proposition 3](https://arxiv.org/abs/0805.2209)
- [Zhang and Chitambar, Proposition 2](https://arxiv.org/abs/2309.09960)

- [PC-5551](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5551)
- [Hirsch et al., Algorithmic construction of local hidden variable models for entangled quantum states](https://arxiv.org/abs/1512.00262)
- [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721)
