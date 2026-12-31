# PC-91541 · Vanishing Hall pump for injective PEPS with controlled blocking maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do finite-range frustration-free lattice models always have zero Hall conductance? (conjecture of Bachmann, Du and Fraas)](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/)

**Partial result**

The pump of Eq. (11) is $O(L^{-\infty})$ for gapped spin families with a unique ground state represented by injective PEPS after bounded blocking with polynomially bounded condition numbers. This includes fixed injective tensors, allows disorder, and requires no gap at other fluxes. A more general sufficient criterion with commuting, possibly non-Hermitian virtual charge insertions works also for the normalized trace at bounded ground degeneracy.

This proves the interacting-class milestone. The paper gives a noncommuting spin family with a direct full-space gap proof. The general frustration-free conjecture, including arbitrary unique ground states, remains open.

## 1. Result

Use the model and the two overlapping disks of the question (radius $L/4$, centers $(\pm L/8,0)$). The Hamiltonian is a spin Hamiltonian with the stated uniform finite-volume bounds and gap. Here is a class for **milestone 2**.

* The unique ground vector is an injective PEPS after blocking into cells of uniformly bounded diameter and size. The blocked tensors can depend on the cells and on $L$. Bonds have bounded range, there is bounded degree, and more than one bond between the same cells is grouped into one. Internal bonds have already been contracted. Take normalized maximally entangled pairs on the links.
* The maps $V_x$ from the incident virtual spaces into the physical block spaces are injective, with condition numbers at most polynomial in $L$ in this representation. This includes fixed injective tensors with fixed blocking. The state is a total charge eigenvector, automatic by uniqueness.

Then the finite-volume charge pump is $O(L^{-\infty})$, meaning faster decay than every inverse power. No path of gapped Hamiltonians, flux gap, edge condition or spatial periodicity of the tensors is assumed. In fact the argument needs only the stated gap and locality of the Hamiltonian and the structure of the state, so it applies in particular to gapped frustration-free parents. Section 5 gives concrete noncommuting examples. We do not settle the full frustration-free conjecture.

## 2. A sufficient condition on the charge action on ground vectors

Use the rank-normalized trace $\omega(X)=\operatorname{Tr}(PX)/\operatorname{Tr}P$ of the ground projection $P$. Write
$$
 C(X,Y)=\omega(X(1-P)Y).
$$
Three useful properties are
$$
 C(X,Y)-C(Y,X)=\omega([X,Y]),\qquad
 \overline{C(X,Y)}=C(Y^\dagger,X^\dagger),\qquad
 C(X,Y)=O(L^{-\infty})
$$
where only the last assertion requires separated supports at distance $\Omega(L)$, with norms and support sizes bounded by polynomials. The first equality uses cyclicity inside $P$. For the last assertion, filter the dynamics of $Y$ by a smooth positive-frequency switch equal to zero up to gap/3 and one from twice gap/3 onwards, with the convention $Y(t)=e^{itH}Y e^{-itH}$. Its filtered operator $Y_+$ has $Y_+P=(1-P)YP$ and $PY_+=0$. Thus $C(X,Y)=\omega([X,Y_+])$. The inverse transform of the switch away from zero is a Schwartz function divided by $t$, by transforming its smooth compactly supported derivative. A possible term at zero multiplies $[X,Y]=0$. Up to a sufficiently small fixed multiple of the separation, use the finite-range Lieb–Robinson bound with factor $(e^{v|t|}-1)e^{-\mu\,\mathrm{dist}}$ for disjoint supports, absorbing polynomial prefactors. This is integrable even after division by $|t|$. Beyond that time the tail gives the claim. This proof works also for degenerate $P$.

Let $q_x$ be the charge summed over cell $x$. Orient short bonds $e$ between cells once and for all and take incidence $\epsilon_{xe}=+1$ at the tail, $-1$ at the head. Suppose there are operators $J_e$ supported within bounded distance of their bonds with polynomial norm and
$$
 [J_e,q_x]=0,\qquad [J_e,J_f]=0,\qquad
 (1-P)\left(q_x-\sum_e\epsilon_{xe}J_e\right)P=0.                     \tag{1}
$$
No adjoint commutation is required. We prove vanishing under (1), even for degenerate $P$. These conditions concern the action on the ground space only in the last identity.

For a union $S$ of cells put $Q_S=\sum_{x\in S}q_x$ and $J_S=\sum_{e}(\sum_{x\in S}\epsilon_{xe})J_e$. This sum is on the boundary. Then
$$
 (1-P)Q_S P=(1-P)J_S P,\qquad
 P Q_S(1-P)=P J_S^\dagger(1-P).                                     \tag{2}
$$
Replacing $J_S$ by its Hermitian part in the first relation would in general be unjustified.

## 3. The two boundary replacements

Use the charge strings $K_A,K_B$ of Zhang–Levin–Bachmann (8)–(11). They are Hermitian and $(1-P)(K_A-Q_A)P=0$, with the analogous identity for $B$. Here $Q_A,Q_B$ refer to the original disks. The sums may be localized to arbitrarily narrow fixed fractional boundary strips with $O(L^{-\infty})$ errors and split into lower ($-$) and upper ($+$) terms by the centers of the terms, as in (9)–(10). Equivalently truncate the quasi-adiabatic integrals of the boundary commutators at distances $\eta L$ for a sufficiently small fixed $\eta$, by the same locality estimate and rapid time tails. All errors below are of this order, including after polynomial sums. Write $\simeq$ for this precision.

Round $A,B$ to unions $S,T$ of cells by their centers. Put $R_A=Q_A-Q_S$ and $R_B=Q_B-Q_T$. These are sums of signed site charges in bounded boundary strips. Split them by height as well. Set $U=K_A-R_A$, $V=K_B-R_B$. Then $(1-P)UP=(1-P)Q_S P$ and likewise for $V,Q_T$. We have
$$
 \omega([K_A^-,Q_B])\simeq\omega([U^-,Q_T])
 =\omega([U^-,V])\simeq\omega([U^-,V^-]).                            \tag{3}
$$
Indeed $R_A^-$ commutes with all site charges. For $R_B^-$ replace $K_A^-$ by $K_A$ in the expected commutator by separation, then $K_A$ by $Q_A$ by its ground-space identity and cyclicity. This gives zero. The term with $R_B^+$ is separated already. The middle equality follows from the full $V$ identity. The geometry used here and below is that the closed lower semicircle of either disk is at a positive macroscopic distance from the upper semicircle of the other. The two intersections have heights $\pm\sqrt{3}L/8$. The assertion persists on the torus and under the small strip thickenings.

For $J_S,J_T$ split the crossing bonds by midpoint height. We calculate the first term of the commutator in (3) using $C$:
$$
\begin{aligned}
 C(U^-,V^-)&\simeq C(U,V^-)=C(J_S^\dagger,V^-)
 \simeq C((J_S^-)^\dagger,V^-)\\
 &\simeq C((J_S^-)^\dagger,V)
 =C((J_S^-)^\dagger,J_T)
 \simeq C((J_S^-)^\dagger,J_T^-).
\end{aligned}                                                        \tag{4}
$$
Each enlargement or restriction uses separation and the last property of $C$. Only on full boundaries did we use (2) or its counterpart for $U,V$.

There is a further replacement, essential for nonunitary tensors:
$$
\begin{aligned}
 C((J_S^-)^\dagger,J_T^-)
 &\simeq C(J_S^\dagger,J_T^-)=C(Q_S,J_T^-)\\
 &=C(J_T^-,Q_S)=C(J_T^-,J_S)\simeq C(J_T^-,J_S^-).                    \tag{5}
\end{aligned}
$$
The swap uses $[Q_S,J_T^-]=0$. Repeating (4)–(5) with the two disks exchanged gives $C(V^-,U^-)\simeq C(J_S^-,J_T^-)$. By $[J_S^-,J_T^-]=0$ these last two ordinary bilinear expressions are equal. Subtraction in (3) gives the claim including the factor $-i$ of (11). The argument uses no locality of the ground projection itself.

## 4. Verification of (1) for injective networks

Discard trivial one-dimensional bonds. The single-cell reduced support is exactly $\operatorname{ran}V_x$: on all other cells the tensor product of injective maps remains injective, and the product of the virtual pairs has full Schmidt rank at $x$. Thus $q_x$ preserves this range by global charge symmetry. On virtual legs put $M_x=V_x^+q_x V_x$ with the Moore–Penrose left inverse. Pulling back the total charge equation gives
$$
 \sum_x M_x|\Omega\rangle=Q_{\rm tot}|\Omega\rangle
$$
for the product of pairs $|\Omega\rangle$ and the scalar total charge eigenvalue.

Expand $M_x$ in identity and traceless factors on each incident leg. They give orthogonal sectors classified by the subset of bonds excited away from their maximally entangled pairs. A subset of at least two bonds in a star belongs to only that star, since parallel bonds were grouped. Its coefficient vanishes, since action on the maximally entangled pairs is injective on one-sided matrices. On a single bond the two endpoint terms cancel, so the head matrix is the negative transpose of the tail matrix $m_e$ in the pair bases. Thus $M_x$ is scalar plus a sum of separate leg matrices. These commute, even if they are nonnormal. This infinitesimal form of virtual symmetry follows directly here.

At the tail $x$ realize $J_e=V_x(m_e\otimes I)V_x^+$, zero off the range. Operators for distinct legs at the same tail commute by $V_x^+V_x=I$. They commute with $q_x$ also, by the range decomposition and the formula for $M_x$. At the other end the transpose rule gives exactly the negative insertion **on the ket**, so (1) follows after removing scalars. The virtual leg dimensions are bounded by the physical block dimensions. The traceless components are obtained by normalized partial traces and scalar subtraction, hence all insertion norms are polynomial by the condition-number assumption. This finishes the theorem.

## 5. A genuinely interacting family and a gap check

Take four qubits per site on the square torus, one for each incident edge. Orient the bonds east and north. The charge is the sum of the tail bits minus the sum of the head bits at a site. Write $s_i=(-1)^{b_i}$ for each of the four local bits. Use the invertible diagonal filter
$$
 A_x(b)=\sqrt{1+\eta\sum_{i<j}s_i s_j},\qquad \eta=1/1000.
$$
Apply the product of these filters to the virtual Bell pairs. The tensor is injective, the charge is conserved, and the filters couple all incident bonds. For each bond $e=xy$ take $p_e$ to be the orthogonal projector with kernel
$$
 (A_x\otimes A_y)\big( |\Phi^+\rangle_e\otimes
                   \mathcal H_{\text{other legs of }x,y}\big).
$$
Group the two outgoing terms at each site into $\Phi_x$. They are positive, bounded, local and charge conserving since the kernels are charge invariant. The common kernel is one-dimensional: on the full lattice, each individual kernel is the global invertible filter applied to its unfiltered counterpart, so intersections commute with this change of variables.

Write $p_e^0$ for the unfiltered projector. We have $\|p_e-p_e^0\|\le6\eta$. Indeed the two-site filter is within $6\eta$ of the identity in norm by the diagonal formula. Each unit vector in the original kernel therefore lies within $6\eta$ of the filtered kernel. For equal-rank subspaces this one-sided bound gives the projection norm difference, by the singular values of the overlap of orthonormal bases (the maximal sine of their principal angles). For distinct adjacent edges the dimension of the joint kernel also stays fixed. The unfiltered pair sum has smallest positive eigenvalue one by commutativity. Eigenvalue perturbation gives
$$
 (p_e+p_f)^2\ \ge\ (1-12\eta)(p_e+p_f),
 \qquad \{p_e,p_f\}\ge-12\eta(p_e+p_f).
$$
Disjoint pairs give nonnegative anticommutators. Each edge has six neighbors for sufficiently large tori, hence $H^2\ge(1-72\eta)H$. This is a gap in the full Hilbert space.

For clarity, the interactions cannot be reduced to a uniformly finite-range commuting spin Hamiltonian with that unique ground state. In the squared amplitudes, identify the two copies of each edge bit. The weights are proportional to $\prod_x(1+\eta\sum_{i<j}s_i s_j)$. Every spin has zero mean by simultaneous reversal. Two horizontal edge spins separated by an arbitrarily long simple row segment have strictly positive correlation: expand the product under independent fair bits. All surviving terms are positive, and pairing the incoming and outgoing edges at each intervening site along the segment gives one surviving term. In contrast, a unique ground state of a commuting bounded-range Hamiltonian has exactly zero connected correlation beyond twice the interaction range. A time-evolved single-site observable stays within one interaction neighborhood because all commuting terms away from the site cancel in the evolution. Its commutator with a distant observable is identically zero, and the frequency projection in §2 proves the assertion. This example uses ordinary spins with nonlinear couplings between virtual pairs. The theorem also covers nondiagonal charge-preserving filters, including cases where the virtual insertion is non-Hermitian as illustrated in the exact test.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251)

[Problem and milestones](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251). [Bachmann, Du and Fraas](https://arxiv.org/abs/2610.21172) for the free-fermion context. [Zhang, Levin and Bachmann](https://arxiv.org/pdf/2107.10316), Fig. 2 and (8)–(11), for the strings and pump prescription. [Nachtergaele and Sims](https://arxiv.org/pdf/math-ph/0506030) for Lieb–Robinson locality. [PEPS symmetry and canonical forms](https://arxiv.org/pdf/0908.1674) for background on virtual symmetries. The charge decomposition used here is derived in the text.
