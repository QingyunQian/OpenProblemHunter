# Exact algebraic root selectors for both universal guarantees

I give an algorithmic answer for every integer $d\ge3$. It specifies the two numbers by finite polynomial generation, real root ordering and sign evaluation, and specifies tight input measurements by real algebraic sampling. Costs can be very large. These are exact dimension-dependent formulas, not asymptotic estimates or a claim of efficient evaluation.

## Input reduction

Set $n=d^2$. Generate $n$ complex columns $v_i$ of length $d$ with real and imaginary coordinates as real variables, and impose $\sum_i v_i v_i^*=I$. Write $M_i=v_i v_i^*$ and allow zero columns. Only these inputs are needed.

Indeed spectrally refine any finite input into rank-one effects. If there are more than $n$ nonzero rays counted with multiplicity, the effects are real linearly dependent. Vary their weights along a dependence until the first zero in either direction. Both directions terminate since the trace forces mixed signs. Interpolate the original family between the endpoints and iterate. Both tasks are affine in the input at **fixed common guarantee** and respect coarse graining. Padding, relabeling, randomization and merging the split outcomes prove the reduction. In particular if any input violates a proposed guarantee then a reduced one does.

## Two explicit polynomials-and-signs tests

In each test $0\le t\le1$. Use the following finite systems, treating complex equalities as pairs of real ones.

**Visibility.** Put $L=(n-1)d^2+1$. For each of $L$ branches take a $d$ by $d$ unitary with columns $u_{\ell j}$, a probability $\pi_\ell$ over branches, and for each $(\ell,j)$ a probability vector $p_{\ell ji}$ over the $n$ labels. Impose
$$
t M_i+(1-t)\operatorname{tr}(M_i)I/d
=\sum_{\ell,j}\pi_\ell p_{\ell ji}u_{\ell j}u_{\ell j}^*.
$$
Orthonormal bases refine all projective measurements. Carathéodory in the affine space of $n$ Hermitian effects summing to identity gives exactly the stated sufficient branch cap.

**Success.** This test only needs $n+1$ branches and real scalar weights on the target rays. Normalize each nonzero $v_i$ to unit direction with projector $P_i$ and put $a_i=\|v_i\|^2$. On a zero column use $P_i=0$ and fix its weights to zero. In each branch take a nonnegative vector $b^\ell$ and let
$$
F_\ell= I-\sum_i b^\ell_i P_i .
$$
Require
$$
F_\ell\succeq0,\quad |\operatorname{supp} b^\ell|+\operatorname{rank}F_\ell\le 2d,\qquad
\sum_{\ell=1}^{n+1}\pi_\ell b_i^\ell=t a_i .
$$
Here $\pi$ is a probability vector. Enumerate allowed support supersets $S$ of size at most $2d$, zero the complement and impose vanishing of the minors of size $2d-|S|+1$ when at most $d$. Positivity uses principal minors. Clear denominators only on the positive-column strata.

To prove equivalence, absorb classical stochastic relabeling into the random choice of deterministic assignments and refine projectors to a basis of $2d$. Compress to the fixed input copy. Each successful effect in a positive-probability branch lies on the target ray by positivity. The compressed rank-one vectors assigned to failure must cover the rank of its effect, giving exactly the budget displayed above. Conversely split $F$ spectrally and take the successful kets $\sqrt{b_i}v_i/\|v_i\|$. Their union is a Parseval frame of at most $2d$ vectors. Pad by zeros and complete its analysis isometry to a unitary, realizing a projective basis with a fixed pure auxiliary qubit. The possible weight vectors have compact union over supports since $b_i\le1$. Their convex hull lives in $\mathbb R^n$, so $n+1$ branches suffice. Averaging automatically gives failure $(1-t)I$. In particular counting just the successful outcomes would give the wrong test.

## Number formula and tight measurements

Here is a root-selection rule using sign-invariant cylindrical algebraic decomposition (CAD) over the rationals. It specifies the numbers without any continuous optimization subroutine or unknown limit.

1. For each test take variable order $t$, input coordinates, simulation coordinates, in that order from base to fiber. Include the input and test polynomials above, $t$ and $t-1$, all simplex conditions and unitary equations. Use the finite Boolean disjunction over supports in the success test. Construct a full sign-invariant CAD. For each input cell above a $t$ cell, label it 1 if the input is invalid or at least one simulation cell above it satisfies the test, and 0 otherwise.
2. In the ordered **point** cells $r_1<\cdots<r_s$ on $[0,1]$ put $g_j$ equal to the product of these input labels over $r_j$. The answer for the given test is the algebraic number
$$
\boxed{\displaystyle \sum_{j=2}^{s}(r_j-r_{j-1})g_j .}
$$
Use the visibility polynomials for $c_d$ and the success polynomials for $q_d$. Endpoints are included because 0 and 1 were inserted. For each fixed input feasibility is closed by compactness and downward closed by mixing with scalar output or certain failure. The intersection over inputs is a closed initial interval. CAD truth invariance forces its right endpoint to be a point cell. This proves the formula.
3. To output **all** tight reduced inputs, take the computed root $r$ as an algebraic constant. With input coordinates now first, then $t$, then simulation variables, retain valid input cells having no successful lift for any $r<t\le1$. This gives precisely the tight frames by an explicit sign test. Output the first cell sample in bottom-to-top stack order as one measurement. Use ordered real roots on sections, midpoints of finite sectors, endpoint shifted by one on half-lines and zero for a whole line. For an arbitrary requested number of outcomes one can likewise test individual tightness using the visibility system with that outcome count, or the same unitary system in dimension $2d$ compressed to its first $d$ rows with the additional flag and affine-space cap $nd^2+1$ for $n$ success labels.
4. If the reduced tight set is empty, this certifies that **no** finite measurement attains the infimum, since the reduction of any particular input uses only finitely many reduced frames. In that case output the first failing input sample at each $t=r+(1-r)/j$, $j=1,2,\ldots$. Their individual optima lie in $[r,t)$. Equivalently one CAD with the positive excess as base variable gives a piecewise algebraic tight family. The branch decision itself takes finite time for each $d$. There is no assumption of continuity at a support change.

For visibility the empty case cannot occur. Suppose a frame $M$ works at $s>t$ and $M'$ is close. Reserve weight $t/s$ for the old simulated measurement at $s$. The remaining effects after subtraction tend to $(1-t/s)\operatorname{tr}(M_i)I/d$. They are positive for nearby inputs, including at originally zero labels where nothing was subtracted. Pick a pivot with positive original trace. The sum of the norms of all nonpivot remainders is strictly below the remaining weight for sufficiently close inputs. For each nonpivot use weight equal to its norm to implement the corresponding normalized binary effect by spectral measurement, routing the complement to the pivot. Send unused weight to the pivot. This proves lower semicontinuity of the optimal visibility, hence attainment on the compact frame space.

## A quantitative obstruction for the auxiliary-qubit test

For any linearly independent $n$-effect rank-one frame let $\sigma$ be the least singular value of the real map $x\mapsto\sum x_iM_i$ in Hilbert-Schmidt norm. Every branch omits at least $d^2-2d$ labels. Its failure matrix therefore has trace at least its Hilbert-Schmidt norm, at least $\sigma\sqrt{d^2-2d}$ by the missing coefficients. Hence
$$
q_d\le 1-\sigma\sqrt{d^2-2d}/d<1.
$$
Such frames exist explicitly. Use the $d$ coordinate vectors and both $e_i+e_j,e_i+i e_j$ for every $i<j$. Their outer products are independent by off-diagonal inspection. Whiten by the inverse square root of their sum. Congruence preserves independence. At the other end $q_d\ge 1/d$ by selecting a ray with probability $a_i/d$ and testing it against its complement. This also gives $c_d\ge1/d$ by distributing failures proportionally to traces.

The finite script checks the real independence construction, cardinality bounds and omitted-label count. The exact root formulas are constructive but no large CAD run or numerical minimizer conjecture is claimed.
