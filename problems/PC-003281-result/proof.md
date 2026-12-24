# Certified sparse real-part signature by local determinant series and a reciprocal tail

Direct algorithm and work, memory and reliability analysis for bounded-stencil two-dimensional localizer families with nested-dissection separators.

Real-part signature equals a resolvent integral. Dyadic panels certified by positive-definiteness tests and one reciprocal tail panel turn it into a finite integer certificate. For a bounded norm-to-line-singular-gap ratio the arithmetic work is $`O(n^{3/2}\log^2 n)`$ and storage $`O(n\log^2 n)`$ at matrix dimension $`n`$, with no diagonalization.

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

## Regression

The small rational test evaluates the same series via polynomial determinants and exact positive pivots. It includes a one-site localizer, an unbalanced triangular example and an ill-conditioned nonnormal shift family. The latter requires many more panels despite its smaller dimension. A bound of eight is used for these tests.

## Context and sources

The photonic localizer tutorial motivates the non-Hermitian count. I use the matrix-sign integral and sparse elimination. The contribution is the adaptive certificate using shifted normal matrices, a formal determinant computation on the same separators, and explicit nonnormal resolution costs. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3281) · [arXiv 2411.03515](https://arxiv.org/abs/2411.03515)
