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

## An algebraic algorithm with a stated domain

Work with real algebraic coordinates including separately the imaginary parts. Search over pairs of parties and two-label decompositions. Higher label splits can be grouped into two. The projectors, equal-label support condition and strictly positive weights are polynomial conditions. Real closed field decision supplies algebraic samples whenever feasible. The test for a coherent split is itself existential, using positive squared Hilbert–Schmidt norm. A successful split either certifies nonlocality or reduces to two strictly smaller local dimension sums.

For a precise decidable subclass fix a bound $M$ on the number of settings and outcomes of each leaf witness. Allow a leaf which is separable, or has a Bell violation within this bound. The former is semialgebraic by a convex combination of at most the square of the total Hilbert dimension in pure product projectors. The latter is semialgebraic by testing POVMs against the convex hull of finitely many deterministic tables. A coherent split is also a terminal certificate. A tree of diagonal splits with these leaves has bounded depth by the initial sum of dimensions. Quantify over the *whole tree* for each finite shape, so a bad first split cannot spoil the algorithm. One can use orthonormal column frames for the sectors and clear positive denominators for the normalized states. This decides membership in the subclass as well as the answer on it. Increasing $M$ gives a halting algorithm under the promise of some such tree. There is no claim of termination on all inputs outside this promise.

For example on the face spanned by $|ii\rangle$ for two parties the test is simply diagonality. With spectators and one-dimensional paired sectors one needs in addition the exact locality status of each spectator state. More generally the rule allows different pairs at different nodes and treats local boundary points without asking for a white-noise margin.

## Prior implications and a larger effective domain

We retract the suggestion that either the coherence implication or increasing the witness-size cutoff on the original promise gives a new decision procedure. The nonzero shield-matrix argument of [Augusiak et al., Eqs. 4–7](https://arxiv.org/pdf/0911.3274) gives a nonzero matrix element on product vectors. Group two labels, pad unequal sectors with zeros, and restrict to the two selected branches. The arbitrary populations are covered by [Zhao et al., Section II, Eq. 8](https://arxiv.org/pdf/1107.5217). Keeping the spectator outputs in the inequality is the lifting of [Pironio, Section IV.1, Eq. 16](https://arxiv.org/pdf/quant-ph/0503179). The explicit witness above is a synthesis of these steps. The arbitrary-rank test also treats the **diagonal** blocks: perfect agreement forces deterministic shared flags, so every populated block has a local model if the whole state does, and local blocks combine by a classical flag. This yields a recursive reduction with no assumption of a classical flag at the other parties.

On a tree with only separable or finitely nonlocal terminal states, a local root must have exclusively separable leaves and hence be fully separable. Exact separability testing by quantifier elimination, as in [Ioannou, Section 2.1.1](https://arxiv.org/pdf/quant-ph/0603199), and enumeration of finite Bell violations already decide that promise. We therefore enlarge the terminal set.

**Additional local certificates.** Admit the two-qubit singlet Werner state $W_v=v|\psi^-\rangle\langle\psi^-|+(1-v)I/4$ for $0\le v\le2/5$. The interval lies within the all-POVM bound in [Designolle et al., Eq. 6](https://arxiv.org/pdf/2302.04721). More generally accept convex mixtures of product-channel images of one such pair on any two parties with product ancillary states on the remaining parties. Ordinary trace-preserving local channels are essential. Their adjoints send every finite POVM to a POVM, preserving Bell locality. Convexity preserves it too. We do not tensor multiple Werner resources.

For output dimension $D$ in total, at most $D^2$ terms are needed by the affine dimension bound. For each term choose the pair from a finite list. Quantify over $v$, positive semidefinite Choi matrices with output partial trace equal to identity, local spectator density matrices, and simplex weights. These are bounded-size polynomial constraints for each fixed dimension. Thus the recursive test with these additional local leaves is still semialgebraic at every cutoff and halts on the enlarged promise. No uniform cutoff for all states is inferred.

**Strict enlargement on the local boundary.** Give both parties a direct sum of a qubit and one extra vector $|2\rangle$. The state
$$
 \rho_p=pW_{2/5}\oplus(1-p)|22\rangle\langle22|,\qquad 0<p<1,
$$
has zero weight on the mismatched sectors. It is local by the two certificates, yet its partial transpose has eigenvalue $-p/20$. It is therefore outside the earlier halting promise. The unit product vector $|00\rangle$ has eigenvalue $3p/20$. Adding $\epsilon(|00\rangle\langle22|+|22\rangle\langle00|)$ preserves positivity exactly for $|\epsilon|\le\sqrt{3p(1-p)/20}$ by the two-dimensional minor. Every nonzero permitted perturbation violates the lifted witness above. Trace distance from the local boundary point is exactly $|\epsilon|$. This gives algebraic entangled local boundary instances of the enlarged algorithm, even arbitrarily close to nonlocal instances.

## Sources

- [PC-5551](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5551)
- [Hirsch et al., Algorithmic construction of local hidden variable models for entangled quantum states](https://arxiv.org/abs/1512.00262)
- [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721)
