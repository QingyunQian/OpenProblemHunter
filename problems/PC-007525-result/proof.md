# Constructive critical-ring MPS by dyadic separation of the occupied and empty bands

[PC-7525](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7525)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

We give a polynomial classical algorithm on the number-conserving free-fermion subclass with a polynomial single-particle separation, using only cut rank and spectral width. It handles multiple bands and both ring boundaries. An explicit fixed spin interaction realizes every large ring length with a unique ground state and gap Θ(1/N). We leave generic interacting chains open.

## Argument

### Scope

Use a constant number of orbitals per site, identifying occupation bits with the spin basis in site order. We assume a polynomial-time specified occupied subspace of a Hermitian one-particle matrix h in the following sense. It is the spectral space below a supplied Fermi level, h has norm at most polynomial and the separation of the last occupied and first empty levels is at least inverse polynomial. The cross block of h at every prefix has rank at most r constant. The required ground vector is the corresponding Slater determinant. A known particle count can replace the level. The matrix can be the appropriate parity-sector matrix of a Jordan–Wigner ring. We do not deduce a single-particle hypothesis from an arbitrary spin gap.

For background see the [MPS review](https://arxiv.org/abs/2011.12127), [critical-chain constructions](https://arxiv.org/abs/2611.17936) and [Gaussian to MPS conversion](https://doi.org/10.1088/2058-9565/addae0). Determinant overlap evaluation is standard. Our point is a dispersion-independent bond and work guarantee from a rank-constrained Sylvester equation, together with a family satisfying the finite-ring promise. The output is an ordinary MPS.

### Per-scale trace norm

Shift the energy origin to midgap. Write Q for the occupied projector and D for a prefix projection. On the occupied and empty spaces respectively set $A=-h|_Q$, $B=h|_{1-Q}$, with spectra in $[g,W]$, $g>0$. Write $X=QD(I-Q)$ as a rectangular map. Then
$$
 AX+XB=-Q[h,D](I-Q)=R,\qquad {\rm rank}(R)\le 2r .
$$
For each dyadic band $[u,2u)$ of A, restrict to its rows, denoting restrictions by subscripts u. With $a=3u/2$,
$$
 X_u=R_u(B+a)^{-1}+(a-A_u)X_u(B+a)^{-1}.
$$
The second operation contracts the trace norm by at most $1/3$. The first term has rank at most $2r$ and operator norm at most $4/3$ by the identity and $\|X\|\le1$. Therefore $\|X_u\|_1\le4r$. Sum over at most $1+\lfloor\log_2(W/g)\rfloor$ bands, extending by zero. This estimate needs no regularity, degeneracy bounds or Fourier basis.

For eigenvalues $p_j$ of QDQ on the occupied space, the singular values of X are $\sqrt{p_j(1-p_j)}$ including zero padding, since $XX^*=QDQ-(QDQ)^2$. Diagonalize QDQ in the occupied orbitals. Each orbital splits into orthogonal prefix and suffix modes of lengths $\sqrt{p_j}$ and $\sqrt{1-p_j}$. Expanding their exterior product gives Schmidt probabilities w equal to products of independent binary probabilities. Fermionic signs do not change these probabilities. Thus
$$
 \log\sum_w\sqrt w=\frac12\sum_j\log(1+2\sqrt{p_j(1-p_j)})\le\|X\|_1 .
$$
For the sorted list the tail beyond L has mass at most $(\sum\sqrt w)^2/L$, by bounding each discarded square root by the sum divided by L. This is polynomially controllable at every cut.

### Construction

Keep L large enough that each discarded mass is below $(\epsilon/(8N))^2$, taking L polynomial by the bound above. Compute top products by retaining at each new bit the L largest partial products. A dropped partial product cannot beat L retained competitors given the same continuation. A prefix basis vector for a retained positive weight is just the determinant of its chosen normalized prefix orbitals. Let $P_i$ project onto this list at cut i, extended by identity. The vector $P_1P_2\cdots P_{N-1}|\psi\rangle$ differs from the determinant by at most $\epsilon/8$ by telescoping contractions. Insert the lists between projections. Each local tensor entry is the overlap of a prefix determinant extended by a physical occupation with a next-prefix determinant, hence zero at mismatched particle counts and otherwise a determinant of the matrix of orbital inner products. At the last cut use the original global determinant. Normalize by MPS contraction.

For clarity about precision, rational fixed coefficients suffice for the explicit example. One may round one-particle entries to inverse-polynomial operator accuracy small compared with g times the target vector error divided by the orbital count. The occupied frame then changes up to internal rotation by $O(\|\Delta h\|/g)$ by spectral subspace perturbation, and the wedge error is at most the sum of orbital errors. Round local entries preserving the band structure. More generally for approximate input with exact cut rank, apply the tail bound to the original determinant and use the triangle inequality for its best rank-L approximation error after perturbation. No resolution of near ties of the Schmidt values is required. Here is one way to handle approximate cut decompositions.

At a cut take a backward stable singular decomposition of the prefix part of the frame. In its right basis the prefix columns are within $\zeta$ in operator norm of orthogonal columns with lengths in $[0,1]$. The suffix Gram is then within $3\zeta$ of the complementary diagonal. Force the necessary zero prefix or suffix lengths from their dimensions (the sorted Gram eigenvalues differ by at most $3\zeta$), and use polar completion on the suffix. More explicitly, choose the right basis from an approximate diagonalization of the prefix Gram, clip the diagonal to $[0,1]$, force the smallest excess entries to zero and largest required entries to one. The two Grams are each within $O(\zeta)$ of complementary diagonals. For either rectangular part, a factor with this new Gram exists within Frobenius distance $O(\sqrt{N\zeta})$: the optimal unitary alignment of factors has squared distance $\mathrm{Tr}(G+H)-2\|\sqrt G\sqrt H\|_1$, at most $\|\sqrt G-\sqrt H\|_F^2$, and use square-root Hölder continuity. The alignment is just an SVD, with arbitrary unitary completion on zero spaces. Thus for each cut there is a nearby determinant with **exact** orthogonal splitting and efficient frames, within $O(N^{3/2}\sqrt{\zeta})$ in vector norm up to phase. Choose this below $\epsilon/(16N)$. Its best retained list loses at most the original rank-L error plus this perturbation, and its projection on the original state loses at most one more perturbation. The lists can vary independently by cut. Standard polynomial-precision unitary decompositions suffice, since the alignment objective tolerates additive error and diagonal probabilities can be rounded to rationals before the split. Construct normalized modes as columns of the completing isometries, without dividing by tiny occupations. Finally approximate the overlap matrices to total per-site operator error below $\epsilon/(16N)$, possible with polynomially many bits since their dimensions are polynomial and exact tensors are overlaps of isometries. Telescoping again and normalizing keeps the overlap at least $1-\epsilon$.

### A fixed example with no even-length restriction

Take two species with two orbitals A,B each per cell. For each species sum the hoppings $A_j^\dagger B_j-A_{j+1}^\dagger B_j$ and their adjoints. Use the spin interaction obtained from the infinite-line Jordan–Wigner image of each local even term, translating the resulting one- and two-cell terms on the ring. With all four modes ordered per cell, the boundary hopping has the twist minus total fermion parity: the local parity string across the seam differs from the ordered long string by total parity and the endpoint anticommutation sign. Thus even is antiperiodic and odd periodic. The bands are $\pm2|\sin(k/2)|$ per species. In the even sector filling all negative levels is unique with $2N$ particles and energy $-4\csc(\pi/(2N))$. In the odd sector the zero modes permit the required parity and give minimum $-4\cot(\pi/(2N))$. These sums follow by summing sines on half-integer and integer momentum grids. Their difference is $4\tan(\pi/(4N))$, smaller than the even-sector pair cost $4\sin(\pi/(2N))$ for $N\ge2$. The unique ground state therefore meets the promised two-sided scaling and its one-particle matrix satisfies the hypotheses.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
