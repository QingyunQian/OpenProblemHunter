# A finite algebraic formula for the optimum and explicit basis selectors

There is a finite step-function construction for **each** dimension, including all endpoint conventions. It outputs real algebraic breakpoints and piecewise algebraic entries of optimal bases. Its cost can be very large. I also give closed forms in dimensions two and three.

## A uniform search cap with no repeated rays

For $d\ge3$ put $B_d=3^{d-1}d!$. Use the group of monomial matrices with cube-root phases modulo common phase, with $B_d$ representatives. Choose a unitary $U$ satisfying
$$
F(U)=\sum_{ij}|U_{ij}|^4=2d/(d+1)
$$
whose columns and all their group images give $dB_d$ distinct rays. Here is why this choice exists and is computable.

For a nonidentity projective group element $g$, the condition $g u_i\sim u_i$ puts a column in a finite union of proper complex eigenspaces, of real codimension at least two. For $i\ne j$, the condition $g u_i\sim u_j$ fixes the ray of the second column given the first, if possible at all. In the perpendicular complex space of dimension $d-1$ this has real codimension at least $2(d-2)$. The remaining frame is arbitrary. These dimension counts use the unitary frame fibrations. The bad set is a finite closed semialgebraic union of codimension at least two. Its complement in the connected manifold $U(d)$ is path connected. Indeed stratify into finitely many smooth strata and perturb a path with fixed good endpoints to be transverse to every stratum. A transverse one-dimensional path misses all of them. Good points arbitrarily close to the identity and Fourier matrix have $F$ on opposite sides of the target since the two values are $d$ and 1. Intermediate value proves existence. Algebraic sampling of the displayed equation, unitarity and the finitely many strict noncollision inequalities gives such a $U$.

Average its basis moment over the group. In the normalized symmetric tensor basis the diagonal phases erase all off-diagonal entries, since distinct unordered pairs have distinct multiplicity vectors modulo three, even after dropping the first coordinate. Permutations equalize the entries within the two types. The repeated-index values are $F/d^2$ and the mixed-index values $2(d-F)/(d^2(d-1))$. Both equal $2/[d(d+1)]$. Thus this is an exact unweighted union, providing a finite cap independent of the requested accuracy. For $d=2$ set $B_2=3$ by the Pauli bases.

## Lower search endpoint

Write $r=d(d+1)/2$. Necessarily $md\ge r$ by rank. The frame operator of the vectors $P_v-I/d$ in the real Hilbert space of traceless Hermitian matrices, averaged over the **distinct** rays, has trace $1-1/d$ and rank at most $m(d-1)$ since each basis sums to zero after centering. The exact first moment kills the cross terms. Squaring the uncentered operator and taking trace gives the same pair sum of fourth powers as $\operatorname{Tr}M_D^2$. Hence
$$
\epsilon^2\ge r\operatorname{Tr}M_D^2-1
\ge\frac{(d-1)(d+1-m)}{2dm}.
$$
The first step is the mean squared deviation of the $r$ eigenvalues of $rM_D$ from one on the symmetric subspace. This argument allows shared rays.

## Formula and construction for arbitrary dimension

Here are finite instructions using real closed field operations (for instance cylindrical algebraic decomposition, CAD). They can be run with $d$ alone, before the tolerance is specified.

1. For $m=\lceil r/d\rceil,\ldots,B_d$ enumerate restricted-growth strings of length $md$ with no repeated symbol in a block of $d$. Start with symbol 1 and allow each next value from 1 to one plus the largest seen. Discard strings with duplicate unordered blocks as redundant for a minimum.
2. For a string with $N$ symbols use $N$ complex vectors with real and imaginary coordinates as variables. Impose unit norms, orthogonality in each block and $|\langle v_i,v_j\rangle|^2<1$ for different symbols. Impose $d\sum P_i=N I$. Form $S=\sum P_i\otimes P_i$. Include all principal minors of the Hermitian matrices
$$
d(d+1)S-N(1-t)(I+\mathrm{Swap}),\qquad
N(1+t)(I+\mathrm{Swap})-d(d+1)S
$$
as nonnegative polynomials. Use $0<t<1$.
3. Use sign-invariant CAD with $t$ the base variable, eliminating coordinates in reverse order of their appearance. Mark a base cell if a lift satisfies every test. Union the marked cells for this $m$, obtaining $E_m$. Record its left endpoint $a_m$ and a bit $b_m$ for whether that endpoint is included. For the empty set use $(1,0)$. Monotonicity makes this interval description exact.
4. Let $h_m(t)={\bf1}_{t>a_m}+b_m{\bf1}_{t=a_m}$. The answer, with $L=\lceil r/d\rceil$, is
$$
m(d,\epsilon)=L+\sum_{k=L}^{B_d-1}\prod_{j=L}^k(1-h_j(\epsilon)).
$$
For the winning index take the lexicographically first working string and first satisfying CAD stack over the cell containing $\epsilon$, ordering children from bottom to top. For a section take its indicated ordered real root, for a bounded sector the midpoint, for a singly unbounded one the finite endpoint shifted by one inwards, and for the entire line zero. Read out the vectors in block order. This specifies explicit basis families by arithmetic and ordered polynomial roots over the tolerance, including at isolated point cells.

The strings encode precisely equality of rays, independent of their vector phases. The minors implement the two required Loewner bounds on the full tensor square. Every feasible collection of minimum size has a retained string and conversely. The cap ensures termination. In particular there is no unresolved feasibility oracle in the formula. Evaluating at an arbitrary real tolerance is by comparison with the algebraic endpoints, with ordinary exact algorithms for rational or algebraic input. No equality test on an arbitrary approximation-only oracle for reals is assumed.

## Small dimensions in closed form

* $d=2$. The optimum is 2 for $\epsilon\ge1/2$ and 3 otherwise. Two different bases have disjoint rays. Each doubled basis spans a plane in the three-dimensional symmetric space. Their projectors sum to an operator with eigenvalue two, giving a relative upper deviation $1/2$. The $Z,X$ bases achieve this since their entrywise squared overlap matrix has singular values 1 and 0. Add $Y$ for exactness.
* $d=3$. The optimum is 2 for $\epsilon\ge1/\sqrt3$, 3 for $1/3\le\epsilon<1/\sqrt3$, and 4 otherwise. At two bases rank forces six rays. The Gram matrix of doubled vectors has identity diagonal blocks and cross block equal to the entrywise square of a unitary. Its largest singular value for the cross block is at least $1/\sqrt3$ by the Frobenius norm. This is exactly the worst relative deviation by the block Gram spectrum. The Fourier choice against the standard basis attains it since doubling permutes frequencies. At three bases the variance bound gives $1/3$. Use the standard basis and the three chirp bases $3^{-1/2}(\omega^{a x^2+jx})_{x=0}^2$ for $a=0,1,2$, $\omega=e^{2\pi i/3}$. They are mutually unbiased by direct root summation. Their four centered frames fill orthogonal traceless planes, yielding equality zero in the variance expression for four bases. Removing any one doubled basis projector from the sum $2I_{\rm sym}$ leaves eigenvalues one and two, giving relative deviation $1/3$ after normalization.

The associated checks verify exact weights, phase sums and the variance expression. The general construction is symbolic and is not a claim that running CAD at large dimension is practical.
