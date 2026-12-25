# Certified sparse real-part signature by local determinant series and a reciprocal tail

Direct algorithm and work, memory and reliability analysis for bounded-stencil two-dimensional localizer families with nested-dissection separators.

[Cerjan, Koekenbier and Schulz-Baldes, Appendix A, Proposition 6, Eqs. (18)–(19)](https://arxiv.org/pdf/2303.09626#page=16) already give the log-determinant and resolvent representation. The contribution here is a certified panel rule with a sparse cost and precision analysis. Dyadic panels certified by positive-definiteness tests and one reciprocal tail panel turn it into a finite integer certificate. For a bounded norm-to-line-singular-gap ratio the arithmetic work is $`O(n^{3/2}\log^2 n)`$ and storage $`O(n\log^2 n)`$ at matrix dimension $`n`$, with no diagonalization. On a fixed-domain second-order mesh with $`B=\Theta(n)`$ and a fixed positive lower bound on $`d`$, the crude uniform panel estimate would give $`O(n^{5/2}\log^2 n)`$ work. With bounded anti-Hermitian part the adaptive estimate below gives $`O(n^{3/2}\log^3 n)`$ work and $`O(\log n)`$ working bits per real scalar after scaling.

## Integral including defective spectra

Let $`L`$ be the specified localizer, $`A(t)=L-itI`$, and let $`B>2\|L\|_2`$ be a computable bound, for example from row and column sums. Put $`d=\min_{\mathbb R}\sigma_{\min}(A(t))>0`$. It exists since the singular value grows at infinity. We need not know $`d`$ to run the algorithm. The desired integer is

```math
s=\frac1\pi\int_{\mathbb R}\Re\,{\rm tr}(L-itI)^{-1}dt.
```

For a triangular form each algebraic diagonal entry $`a+ib`$ contributes $`a/[a^2+(b-t)^2]`$. This proves the identity without requiring diagonalizability or computing that form. Use the central interval $`[-B,B]`$. The two tails together become

```math
\int_{-1/B}^{1/B}\Re\,{\rm tr}\,[L(I+iuL)^{-1}]du
```

before division by $`\pi`$, by $`u=1/t`$ and removal of the purely imaginary $`inu`$ term in the trace before the Jacobian.

## A finite certified rule

Bisect a central panel of midpoint $`t`$ and half-width $`h`$ unless

```math
A(t)^*A(t)-4h^2 I\succ0.
```

Test by sparse Hermitian LDL with positive pivots. This cannot miss a sharp off-center peak because singular values change by at most the change of shift. In exact arithmetic every $`h<d/2`$ passes. At finite precision allow inconclusive tests to split, but increase precision in parallel with depth. For example retry from scratch with doubled precision and a depth cap increasing by one each time. Strictly positive tests on a sufficiently fine fixed grid eventually certify. No decision on an exactly zero trial pivot is needed.

On an accepted interval expand $`(A(t)-izI)^{-1}`$ about $`z=0`$ through degree $`p-1`$. The geometric ratio is at most $`1/2`$ for $`|z|\le h`$. The integrated absolute trace remainder is bounded by $`2n\,2^{-p}`$ since $`2h\|A^{-1}\|\le1`$. On the tail the ratio is $`\|L\|/B<1/2`$ and the same bound follows. With $`J`$ total panels including the tail, take $`p=\lceil\log_2(16 n J)\rceil`$. The total error before division by $`\pi`$ is at most $`1/8`$. Enclose the computed real integral including arithmetic errors to additional radius at most $`1/8`$, and divide by an interval enclosure of $`\pi`$ refined until unique integer rounding is certified. Recover right count $`(n+s)/2`$ and verify parity. For input uncertainty $`\|\delta L\|\le\epsilon`$ one can also certify stability if every central panel has $`h>\epsilon`$ and $`B-\|L\|>\epsilon`$, since the panel minimum is at least $`h`$. Otherwise refine the input or report no uncertainty certificate. A small eigenvalue real part alone is not a conditioning estimate.

## Sparse implementation

For each center form the polynomial matrix

```math
M(z)=A(t)^*(A(t)-iz I).
```

Its log determinant derivative multiplied by $`i`$ is exactly the needed resolvent trace. The first factor is frozen. For the tail use $`I+iuL`$ and multiply its log derivative by $`-i`$. Work in truncated power series through degree $`p`$ with ordinary scalar elimination, using a common symmetric fill ordering. At the expansion point the constant matrix is positive definite or identity, so every pivot has nonzero constant coefficient and is invertible as a formal series. There is no complex logarithm branch choice. Sum pivot derivatives divided by the pivots through degree $`p-1`$, multiply by the indicated imaginary unit and integrate even terms with weights $`2h^{j+1}/(j+1)`$. Use outward-rounded interval operations, or exact rational complex arithmetic for rational data. If any division is inconclusive increase precision. Products of the full determinants are never needed. The shift products used here are auxiliary linear algebra and do not deform the spectrum to a reference.

For bounded physical stencil with bounded local block dimension the squared graph still has separators of order $`\sqrt n`$ on regular two-dimensional meshes. A separator front costs cubic work and quadratic storage in its size. Summing recursively gives $`O(n^{3/2})`$ work and $`O(n\log n)`$ stored entries per scalar factorization. Series updates and divisions by schoolbook recurrences cost $`O(p^2)`$ per operation and $`O(p)`$ per entry. Processing panels one at a time therefore takes

```math
O(Jp^2 n^{3/2})\ {\rm work},\qquad O(p n\log n)\ {\rm memory}.
```

The binary subdivision tree uses fewer than twice as many tests as leaves. Exact tests give $`J=O(1+B/d)`$, also achievable with sufficient precision to certify all tested panels of width parameter $`h\le d/4`$. To see the bound, uniform bisection to that scale suffices. This compares to dense full spectral work $`O(n^3)`$ and memory $`O(n^2)`$. For very small $`d`$ the advantage can disappear. Normal equations cost conditioning squared, so validated positive pivots and the final enclosure are essential. The algorithm never rounds an unresolved count. Sparsity alone without separator assumptions gives no such fill guarantee.

## Mesh refinement and number of panels

Let $`G=\operatorname{Im}(H-EI)`$, where $`\operatorname{Im}A=(A-A^*)/(2i)`$. The off-diagonal blocks cancel in $`\operatorname{Im} L=\operatorname{diag}(G,G)`$. Hence for a unit vector the absolute imaginary part of the quadratic form gives
$`\sigma_{\min}(A(t))\ge |t|-\|G\|`$.
Use a test guaranteed to accept whenever $`\sigma_{\min}(A(t))\ge4h`$ and to reject or subdivide unless it exceeds $`2h`$. At scale $`h`$ all internal nodes have $`|t|\le\|G\|+4h`$, so at most $`O(1+\|G\|/h)`$ split. None split at $`h\le d/4`$. Summing the geometric part and counting the levels gives
```math
 J=O(1+\|G\|/d+\log(B/d)).
```
Every leaf has $`h\ge d/8`$. Thus a bounded imaginary potential and a uniform singular gap suffice for the improved mesh cost in the headline. A complex absorbing coefficient multiplying second derivatives can instead make $`\|G\|`$ grow with the mesh. With no bound on this ratio use the crude estimate. The assumptions are on the actual scaled discretization in the Euclidean inner product.

## Sufficient precision, including a way around interval growth

Here is a constructive fixed-point version. It supplies a worst-case bound independently of the behavior of naive interval elimination. Take $`B`$ a power of two with a strict factor-two margin, divide matrix and shifts by it and do the reciprocal substitution in these scaled coordinates. Write $`r=h/B`$ for a central panel, $`r=1`$ on the reciprocal interval. Work on $`x\in[-1,1]`$ with shift increment $`rx`$. From here all matrices and centers in this section are scaled. Entries must be known exactly or available to the indicated absolute accuracy, with the cost of obtaining them separate.

Use the sum of spectral norms of coefficients for matrices of polynomials truncated modulo $`x^{p+1}`$, and the coefficient 1-norm for scalars. These norms are submultiplicative. Round a completed real or imaginary coefficient to absolute error at most $`u`$. Dyadic products and each dot product can accumulate exactly in a wider register before rounding. Choose
```math
 K=2^{12} n J (p+1)r^{-2},\qquad u\le K^{-40}.
```
Use $`J=p=1`$ for the preliminary positivity tests. The generous powers simplify the estimates. Below, bounds absorb the roundoff in both real components.

**Testing.** Test $`A^*A-9r^2 I`$ by symmetric Schur updates. Abort that panel and bisect if a real pivot is below $`r^2`$, or if an entry magnitude exceeds 16. Recompute each updated entry as the current entry minus the outer product divided by its pivot, rounded once to the lattice, preserving Hermitian symmetry. Each rounding error is exactly an additive perturbation in the trailing block of the input since earlier Schur complements subtract terms independent of that block. This also holds for the sum of all such errors by induction. With input entries rounded to $`u`$, initial formation error and all updates cost at most $`100 n^2u<r^2`$ in spectral norm (each entrywise update costs at most $`2nu`$ in norm). Successful tests prove positivity of a perturbed matrix, hence $`\sigma_{\min}(A)>2r`$. When $`\sigma_{\min}(A)\ge4r`$ every perturbed matrix has least eigenvalue above $`6r^2`$, norm below 16, and its Schur complements inherit those bounds by compression of the matrix and of its inverse. Thus the guards cannot fail there. Exact comparison to a threshold uses dyadic squares.

**Series.** Write $`M=A^*(A-irxI)`$ or $`M=I+ixL`$ for the tail. Its norm in the series algebra is at most 4. Every principal block has inverse norm at most $`2/r^2`$. In the central case let $`U`$ select its columns and $`V=AU`$. Factor the block as
$`V^*V(I-irx V^+U)`$, where $`V^+`$ is the left pseudoinverse. Since $`r\|V^+\|<1/2`$, the geometric series proves the assertion. For the tail use $`\|L\|<1/2`$. For a total additive series perturbation of norm below $`r^2/8`$, all these inverse bounds become at most $`4/r^2`$ by Neumann expansion. Every trailing Schur complement then has norm at most $`5+100/r^2<K`$, by its block formula. Every scalar pivot has inverse norm at most $`4/r^2<K`$ since that inverse is a diagonal entry of an inverse principal block.

To see that the perturbation budget holds, compute a Schur entry update $`a-bc/q`$ by dividing the product by the pivot $`q`$ in coefficient order. Compute each numerator exactly from the stored dyadics and previously rounded quotient coefficients, then round the scalar division once. For the computed quotient $`z`$ this gives
$`\|qz-bc\|\le 2(p+1)u|q_0|`$.
Consequently $`\|z-bc/q\|\le K^4u`$. Subtraction is exact on the same lattice. As for testing, absorb this update error into the trailing input block. Even using a sum over all entries and steps, including initial formation, the total is below $`K^9u<r^2/8`$. This closes the induction starting with the rounded input. In particular each computed pivot is an exact pivot for the **same** final perturbed series $`\widetilde M`$, since later trailing perturbations never change earlier pivots.

**Final integral.** Compute $`q'/q`$ through order $`p-1`$ in the same way, adding at most $`K^4u`$ per pivot. Differentiation between the two truncation orders costs a factor at most $`p`$. The identity
$`\widetilde M^{-1}-M^{-1}=-\widetilde M^{-1}(\widetilde M-M)M^{-1}`$
and $`|\operatorname{tr}X|\le n\|X\|`$ bound the change in the logarithmic derivative by
$`np(K^2\cdot4+K)K^9u`$.
In these dimensionless variables the Jacobian is already included in the log derivative. Multiply by the unit imaginary factor and integrate with weights at most two, rounding each weighted coefficient once. Including the quotient errors the bound per panel is below $`K^{18}u<1/(8J)`$. Sum on a common dyadic grid. For example use a rational approximation to $`\pi`$ within $`1/(16n)`$ (Machin's formula and alternating arctangent series suffice). For the nearest integer check the pre-division discrepancy is at most $`1/8+1/8+1/16`$, below half the spacing even for that approximation.

The integer parts and temporary accumulators also fit in $`O(\log K)`$ bits. Indeed the intermediate products above have polynomially bounded size in $`K`$, the quotient recurrence has the residual bound for every prefix, and exact products of a constant number of fixed-point values require only a constant multiple of the fractional width. Complex division can multiply numerator and denominator by the conjugate before integer division. Thus $`b=O(1+\log(n B/d))`$ bits suffice throughout with this rule, locally determined by $`r`$, the final panel count and the order. This requires no gap oracle. With schoolbook operations the bit work is $`O(Jp^2 n^{3/2} b^2)`$ and storage $`O(p n\log(2n)b)`$ bits. One can count leaves first and regenerate them in depth-first order. Exponent and input encoding costs are separate. A noisy physical matrix whose uncertainty can close the gap cannot be certified by merely increasing arithmetic precision.

## Regression

The small rational test evaluates the same series via polynomial determinants and exact positive pivots. It includes a one-site localizer, an unbalanced triangular example and an ill-conditioned nonnormal shift family. The latter requires many more panels despite its smaller dimension. A bound of eight is used for these tests.

## Context and sources

The photonic localizer tutorial motivates the non-Hermitian count. I use the matrix-sign integral and sparse elimination. The earlier integral is the starting point. I add the shifted normal tests, reciprocal tail, graded panel count and finite precision certificate. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3281) · [arXiv 2411.03515](https://arxiv.org/abs/2411.03515)
