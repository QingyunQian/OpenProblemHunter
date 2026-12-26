# Unit edges via a balanced collective-spin mediator

## Result and conventions

Both interactions in PC-16108 are QMA-complete for the full-space minimum on simple graphs. I give one reduction covering both. The Heisenberg hardness conclusion also has independent prior solutions discussed in the README. The main target here is XY with **no prescribed magnetization**.

Start with the positive-weight problem for the same interaction, QMA-hard by [Piddock and Montanaro, Theorem 2](https://arxiv.org/pdf/1506.04014). Weights are polynomially bounded. Rounding all weights to multiples of a common inverse polynomial changes both thresholds by at most the sum of the operator-norm errors. Choose this less than a tenth of the gap. Rescale to a polynomial list of unit edges, allowing repetitions **only in the source**. We simulate each occurrence independently.

Write $\sigma=(X,Y,Z)$ and $S=\sigma/2$ on one spin. Use $\eta=0$ for XY and $1$ for Heisenberg. The edge is $h=X X+Y Y+\eta Z Z$. Fix a large integer $J$, put $N=2J$. For each occurrence $uv$ introduce a fresh $K_{N,N}$ with sides $A,B$. Join $u$ to $A_1,B_1$ and $v$ to $A_2,B_2$. These are the only edges besides those inside the complete bipartite graphs. Denote collective spins by $A,B$, their sum by $T$, and set $C_i=S_{A_i}+S_{B_i}$. The mediator and one port coupling are
$$
 H_b=4(A_x B_x+A_y B_y+\eta A_z B_z),\qquad
 V_{u,i}=2(\sigma_u^- C_i^++\sigma_u^+ C_i^-+\eta Z_u C_i^z),
$$
where $\sigma^\pm=(X\pm iY)/2$ and $C^\pm=C^x\pm i C^y$.

We prove that for $r$ occurrences the minimum is
$$
 r E +r c_J + w_J\,\lambda_{\min}(H_{\rm source})
 +O((1+r)^5 J^{-5/2}),\qquad w_J=\Theta(J^{-2})>0.
$$
Here $E$ is the isolated mediator minimum. The offset and coupling can be computed efficiently. A crude norm expansion around just the ground state would fail because the mediator gap is of constant order.

## 1. Spectral estimates of the isolated block

Use the usual spin addition decomposition. On a side with spin $J$ the subspace is the symmetric tensor power, with multiplicity one. Write $g$ for the normalized ground vector. In the Heisenberg case
$H_b=2(T^2-A^2-B^2)$.
The minimum $E=-4J(J+1)$ occurs on the unique singlet of the two maximal spins. The next total-spin sector costs 4, and a side spin defect costs at least $4J$. Under exchange of the sides the maximal-spin coupled sector of total spin $l$ has parity $(-1)^l$ (integer $J$). This also follows by constructing its highest weight from $2J-l$ antisymmetric pairs followed by symmetrization on each side.

For XY we need more information. The identities
$$
 H_b+4J(J+1)=2(T_x^2+T_y^2)+2(A_z^2+B_z^2)
 +2[2J(J+1)-A^2-B^2]
$$
show that side defects still lie at shifted energy at least $4J$. In the maximal sectors use $M=T_z$ and multiply the basis by $(-1)^{J-m_A}$. The off-diagonal entries become negative. At $M=0$, writing $x=m_A$, the shifted quadratic form is
$$
 \sum_{x=-J}^{J-1}2[J(J+1)-x(x+1)]|u_{x+1}-u_x|^2
      +4\sum_x x^2|u_x|^2 . \tag{1}
$$
The first two eigenvalues of this form divided by $J$ tend to $2\sqrt2,6\sqrt2$. Its positive ground vector satisfies $\sum x^2|u_x|^2/J\to 1/(2\sqrt2)$.

Here are details justifying the limits. With mesh $J^{-1/2}$ and values $J^{1/4}u_x$ at $y=x/\sqrt J$, the step functions preserve norm. On bounded intervals the divided kinetic form equals the integral of the squared derivative of the linear interpolation with cell coefficients tending uniformly to 2. The divided potential converges locally to the weight $4y^2$. For bounded divided energy the step-function tails have squared norm at most $O(R^{-2})$ beyond $|y|=R$, and on every compact the linear interpolants have bounded first Sobolev norm and differ from the step functions by $o(1)$ in norm. Local compactness, a diagonal subsequence and the tail bound give strong convergence in $L^2$ for subsequences. Weak lower semicontinuity on each compact gives the lower bounds on the two terms separately. Smooth compactly supported trial functions sampled on the mesh give the upper bounds by Riemann sums. Apply min-max to the first two eigenvectors, preserving orthogonality in the limit. The limiting oscillator $-2\partial_y^2+4y^2$ has the stated eigenvalues and Gaussian ground function proportional to $\exp(-y^2/\sqrt2)$. Equality of the ground energy limit forces convergence of the two nonnegative terms individually. The identical argument at **fixed** $M=1$ gives the same limiting first two eigenvalues. In fact its hopping magnitude between $x,x+1$ is $2\sqrt{d(x)d(x-M)}$ with $d(x)=J(J+1)-x(x+1)$. On compacts in the scaled coordinate the geometric and arithmetic means differ by $O(1/J)$ for fixed $M$, and the leftover diagonal after taking out the kinetic differences is at least $2[x^2+(x-M)^2]$ everywhere by the arithmetic mean bound.

For uniformity in **all** magnetizations, let $v$ be normalized in sector $M$, extended by zero to the entire $x$ grid. Also place the same sequence at $x-M$. The energy of $v$ is bounded below by the average of the two $M=0$ energies of these placements of $|v|$, by the hopping formula and arithmetic mean. If $u$ is the positive ground sequence from (1) extended by zero, and $d_0$ the zero-sector gap, the excess over $E$ is therefore at least
$$
 \frac{d_0}{2}(1-|\langle u,\tau_M u\rangle|),
$$
using the norm of a sum of two rank-one projections on the integer line. Here $\tau_M$ translates by $M$. For nonzero $M$ this is bounded below by a positive constant independent of $J$. Indeed $u$ has second moment $O(J)$, so a shift by at least $K\sqrt J$ has overlap at most $1/2$ for a large fixed $K$, by splitting into tails. Reach that distance by at most $1+K\sqrt J$ shifts by $M$ and use the triangle inequality on the vector difference. This proves uniqueness and a uniform gap. The ground energy is $E=-4J(J+1)+(2\sqrt2+o(1))J$.

We also need that at most one eigenvector in each $M$ lies within $\delta J$ of $E$, for a sufficiently small absolute $\delta>0$. Use the preceding compactness argument. Any sequence of sectors with two eigenvalues within $o(J)$ of $E$ must have $M/\sqrt J$ bounded by the potential bound. Pass to a subsequence with limit $\mu$. On scaled compacts the kinetic coefficient $2\sqrt{d(x)d(x-M)}/J^2$ tends uniformly to 2. The remaining potential divided by $J$ is at least $2[y^2+(y-\mu)^2]$ in the limit. The same compactness gives two orthonormal limits with Rayleigh quotients at most $2\sqrt2$ for the oscillator translated by $\mu/2$ and raised by $\mu^2$. This contradicts simplicity of its ground state. Hence the asserted uniform $\delta$ exists. In any low sector the unique lowest mode has exchange parity $(-1)^M$, by positivity in the staggered basis and reflection $x\mapsto M-x$.

## 2. The transverse susceptibility has the necessary sign

Let $P$ be the spectral projector of one isolated block onto excess energies below $\delta J$ for a sufficiently small fixed $\delta$ (chosen below both side-defect bounds). Write $R$ for the inverse of $H_b-E$ on $1-P$, zero elsewhere. In XY, $P C_i^\pm P=0$ since a port is exchange even and changes $M$ by one. In Heisenberg, $P C_i^\alpha P=P T^\alpha P/N$ by symmetry. These operators preserve total spin and annihilate the singlet. In particular $C_i^\pm g$ is high in both cases.

Put
$$
 G_{ij}=\langle g,C_i^-R C_j^+g\rangle,\quad
 G_*=\langle g,T^-R T^+g\rangle .
$$
All are real. Simultaneous port permutations give
$G_{12}=(G_*/N-G_{11})/(N-1)$. For Heisenberg $G_*=0$ and $G_{11}=\Theta(1/J)$. Indeed $\|C_1^+g\|^2=1+E/(3N^2)$ by isotropy and the singlet. The excited vector has one side spin $J-1$, the other $J$, and total spin 1, hence excess $4J+4$. The side statement follows by singling out one spin in a symmetric tensor power. Its remaining spins stay symmetric. The total-spin statement follows from the vector transformation law on a singlet.

For XY the same norm is $1+E/(2N^2)=1/2+o(1)$. Spin flip symmetry and the double commutator give
$$
 \langle C_1^+g,(H_b-E)C_1^+g\rangle
 =\tfrac12\langle [C_1^-,[H_b,C_1^+]]\rangle
 =-E/N+O(1)=2J+o(J).
$$
For instance the inner commutator is $-4(S_{A_1}^z B^++S_{B_1}^z A^+)$. The two terms commuting at the same selected site give $-2\langle S_{A_1}^- B^++S_{B_1}^- A^+\rangle$ after halving. The crossed terms involve only two sites. Thus $G_{11}\ge (1/8+o(1))/J$ by Cauchy–Schwarz.

In contrast $T^+g$ stays in the maximal side sectors with $M=1$ and even parity, orthogonal to the lowest mode there. The fixed-sector oscillator gap is $(4\sqrt2+o(1))J$. By (1) and the shifted Hamiltonian identity,
$$
 2\|T^+g\|^2= E+4J(J+1)-4\langle A_z^2\rangle
 =(\sqrt2+o(1))J .
$$
Therefore $G_*/N\le (1/16+o(1))/J$. The high inverse bound gives $G_{11}=O(1/J)$. In either model
$$
 w_J=-4G_{12}=\Theta(J^{-2})>0 .
$$

## 3. Controlling the entire low band

Here are details because an uncontrolled third-order remainder could be as large as the desired interaction. Subtract $rE$, call the nonnegative uncoupled Hamiltonian $H_0$, put $V=\sum V_{u,i}$ over all ports, and reuse $P$ for the tensor product of the low projectors, with identity on the old spins. Let $Q=1-P$ and $R=Q(H_0|_Q)^{-1}Q$. Then $\|R\|\le1/(\delta J)$ and $\|V\|=O(r)$. Write $P_0$ for all mediators in $g$.

On $P$, $PVP$ has norm $O(r/\sqrt J)$ (zero for XY, and $T^2=O(J)$ per low Heisenberg block) and annihilates $P_0$. The uncoupled lower gap on $P-P_0$ is uniform. The lowest eigenvalue $z$ of $H_0+V$ lies in $[-O(r^2/J),0]$ when $J$ is sufficiently large compared to $(1+r)^2$. The upper estimate uses $P_0$. For the lower estimate complete the square on $Q$, losing $O(r^2/J)$ on $P$. The Schur complement at $z$ on $P$, before subtracting $zP$, is
$$
 PH_0P+PVP-PVRVP+PVRVRVP+O((1+r)^4/J^3). \tag{2}
$$
This follows by the norm-convergent inverse expansion with insertions $QVQ-zQ$. At the true minimum the complement after subtracting $zP$ is positive semidefinite and singular, since the eliminated block is positive definite.

For a term starting and ending in $P_0$ the two or three insertions in either displayed correction must involve the same mediator. A lone insertion on a fresh mediator cannot have a ground-to-ground matrix element, and the inverses are diagonal in the block energy decomposition. In the quadratic term the same holds starting in $P_0$ and ending anywhere in $P$, since the first insertion produces a high excitation that must be removed.

* In $P_0$ the same-port quadratic and cubic terms are scalars on the single external spin. Simultaneous rotations around $z$ and the simultaneous spin flip force this, since the block projectors and ground density respect both. Define $c_J$ as the sum over the two ports of these scalar contributions **with the signs in (2)**, using the one-block inverse. The two distinct-port quadratic terms give $-8G_{12}(\sigma_u^+\sigma_v^-+\sigma_u^-\sigma_v^+)$ by spin flip and $z$ rotations. For Heisenberg isotropy supplies the same Pauli coefficient on $Z_u Z_v$. This is exactly $w_J h_{uv}$.
* A mixed cubic ground matrix element is $O(J^{-5/2})$. One port occurs only once. Average its index over the $N-1$ positions other than the repeated port, using simultaneous permutation invariance of the mediator. The operator at that slot becomes $(T^\alpha-C_i^\alpha)/(N-1)$, with the same external Pauli factor. At an end its action on $g$ costs $O(J^{-1/2})$ in norm. In the middle use $\|T^\alpha R\|=O(J^{-1/2})$ on the one-block space, for the components present in the interaction. This follows from $(T^\alpha)^2\le C(H_b-E+J)$ by the shifted identities. With the other inverse, this again gives $O(J^{-5/2})$.
* The quadratic off-diagonal block from $P_0$ to $P-P_0$ is $O(r J^{-3/2})$. For a repeated port in XY, two raises or two lowers of the external spin vanish. Net zero change of $M$ returns only to $g$ within the low sector. In Heisenberg the operator on one external qubit transforms as scalar plus vector. An invariant transition from a singlet therefore reaches at most total spin 1, and exchange parity excludes 1. For distinct ports, the final low subspace has maximal side spins and is pointwise fixed by simultaneous port permutations. Average the first index as in the cubic estimate and use $\|R\|=O(1/J)$.

The remaining cubic off-diagonal block is at most $O(r^3/J^2)$. A second Schur complement on $P-P_0$, whose inverse at the minimum is bounded by a constant, costs at most $O(r^2/J^3+r^6/J^4)$ plus the higher remainder for $J\gg (1+r)^2$. Combining these estimates proves the minimum formula. In particular the small gap of the collective modes has not been used as a large penalty.


## 4. Computability and reduction size

Only one isolated block and at most one additional external spin are needed to calculate $E,w_J,c_J$. Keep the selected spin on each side distinguished and the remaining $N-1$ spins per side fully symmetric. This polynomial-dimensional invariant space contains $g$ and is preserved by single-port operations and the unperturbed inverses. For $G_{12}$ use the permutation formula, with $T^+$ also acting inside this space. In the scalar cubic expression both end vectors after a single insertion are high. Consequently all the needed inverse matrix elements can use the inverse on the entire orthogonal complement of $g$ instead of the cutoff. One may implement it as $(H_b-E+|g\rangle\langle g|)^{-1}-|g\rangle\langle g|$.

The collective-spin matrix elements use square roots of integers of polynomial bit length. The ground gap is bounded below by a constant, so ordinary polynomial-precision Hermitian eigenvalue bisection, projection and linear solution suffice. For example approximate the matrix in operator norm to inverse polynomial accuracy, bisect the lowest two eigenvalues by inertia, and obtain the projector by inverse iteration on a full coordinate basis retaining a vector of largest output norm. The simple gap controls projector errors and the resolvent identity controls inverse errors. The full block energy is polynomial in $J$. A fixed number of products introduces only polynomial error amplification.

For source gap $\Delta$ let $J$ be an integer at least $C(1+r+\Delta^{-1})^{16}$ with a sufficiently large universal constant. The error in the minimum is then below $w_J\Delta/10$. All asymptotic local bounds involve **only** $J$ and fixed operator conventions, so the constant is independent of the source. This existence proof of polynomial reduction does not need a numerical value of the cutoff. Alternatively pad the source and handle a finite initial range by hardwiring, using any growing extra polynomial factor. Map the two thresholds by the positive affine transformation in the minimum formula with outward margins $w_J\Delta/5$, allowing another $w_J\Delta/20$ of rounding. The resulting promise gap is inverse polynomial in the output size. The graph is simple, all edges have unit weight and there is no restriction on the state. Membership in QMA follows by sampling an edge and measuring a Pauli term with the usual inverse-polynomial verification gap.

### Finite checks

`verify.py` checks the tridiagonal energy and response calculations. In the basis $m_A=m$, $m_B=-m$, the symmetric component of $C_1^+g$ is $T^+g/N$. For the defect on side $A$ the coefficient at $m+1$ is, up to a common sign, $g_m\sqrt{(J-m)(J-m-1)}/N$. This follows by resolving the selected spin into up and down and projecting the remaining symmetric spin coupled to it onto spin $J-1$. The second defect contributes equally. The check uses the two corresponding tridiagonal inverses and tests the sign of the cross response. It illustrates the strict sign margin. The asymptotic proof above supplies uniformity.
