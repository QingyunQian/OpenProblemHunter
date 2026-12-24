# Two retained slices in the generic subrank bound

For [PC-90536](https://github.com/OpenRSI-Foundation/physics-commons/issues/3858), let $T$ be a generic complex tensor of format $n\times n\times n$. Choose positive integers $r,s$ with $rs\le n-2$ and put $m=n-r-s\ge2$. Then

$$
\boxed{\ \widetilde Q(T)\ \ge\ \sqrt[3]{2m(m-1)}+(rs)^{2/3}.\ }
$$

In particular, with $r=\lfloor\sqrt{n-2}\rfloor$ and $s=\lfloor(n-2)/r\rfloor$, the lower bound is

$$
(1+\sqrt[3]2-o(1))\,n^{2/3}.
$$

This improves the leading constant 2 in [Qian and Yu, #4705](https://github.com/OpenRSI-Foundation/physics-commons/issues/4705). The exponent and the question of equality with $n$ remain open. The improvement comes from keeping an entire two-slice pencil alongside the rectangular corner. Losing one column converts the pencil to a tight support with full uniform marginals.

## 1. A pencil on the untouched indices

Use the first tensor factor as slice index. The first two matrices of a generic tuple are simultaneously equivalent, by invertible row and column maps, to $I_n$ and $\mathrm{diag}(\lambda_i)$ with distinct $\lambda_i$. Indeed invert the first matrix then diagonalize the second. Fix disjoint index sets $R,S$ of sizes $r,s$ and let $K$ be the remaining $m$ indices. Keep rows $K\cup R$ and columns $K\cup S$. The pencil lives only on $K\times K$. The $R\times S$ corners of the next $rs$ matrices are generically a basis. This assertion is simultaneous with the pencil normalization. For each fixed regular first pair with simple spectrum, fix any such normalization. The later slices are freely variable under its invertible maps, so the corner determinant is a nonzero polynomial in their entries. Existence of the normalization with these properties is constructible by projection (use auxiliary inverse matrices and require the two nonvanishing determinants for invertibility, the Vandermonde product and the corner determinant nonzero). The set is dense by the fiber argument, hence contains a nonempty Zariski open subset. Intersect the three such generic opens for the three choices of distinguished party.

Change the next $rs$ slices among themselves to obtain matrix units on the corner. Drop all later slices. Multiply rows and columns indexed by $K$ by $t$, and the first two slices by $t^{-2}$. The only negative powers introduced are canceled by the exact pencil support. At degree zero the two terms are locally disjoint,

$$
 (I_m,\mathrm{diag}(\lambda_i)_{i\in K})\quad\oplus\quad
 \sum_{i=0}^{r-1}\sum_{j=0}^{s-1} e_{ij}\otimes e_i\otimes e_j.
$$

The off-corner parts of every additional slice vanish to order at least one. All terms have degree at most two.

Let $V_{ij}=\lambda_i^j$ for $i\in K$ and $0\le j<m$. Multiply the pencil on the right by columns $0,\ldots,m-2$ of $V$ and on the left by $V^{-1}$, extending the maps by the identity on the corner. The resulting pencil has support exactly
$$
 (b,j+b,j),\qquad b\in\{0,1\},\quad 0\le j\le m-2.
$$
All entries there are one. The omitted column avoids wraparound of the last power. Denote this restricted constant term, including the corner, by $D_A$ and its cyclic versions by $D_B,D_C$.

## 2. Entropy extraction

A support is tight if injective integer labels on the three axes sum to zero at every supported triple. Use the labels $b,-(j+b),j$ on the pencil and $is+j,-is,-j$ on the corner. Add $(M,M,-2M)$ to the latter labels for $M=10(m+rs)$ to separate the two blocks. Thus the whole support is tight. Products stay tight by encoding labels in a sufficiently large radix.

On the pencil assign masses
$$
 p_{0j}=\frac{m-1-j}{m(m-1)},\qquad p_{1j}=\frac{j+1}{m(m-1)} .
$$
Each slice has mass $1/2$ and each column has mass $1/(m-1)$. The interior row $i$ collects $(m-1-i+i)/[m(m-1)]=1/m$ and each endpoint has this same mass. Use uniform mass on the corner, whose marginal sizes are $rs,r,s$.

Give the pencil probability $p$ and take these two conditional laws. On the grouped tensor $D_A\otimes D_B\otimes D_C$ use the product of the three cyclic laws. Each of the three grouped marginal entropies in bits equals
$$
 3h_2(p)+p\log_2(2m(m-1))+(1-p)\log_2((rs)^2).
$$
Here disjointness of the blocks on **every** local space is essential. By [Strassen's tight three-tensor formula, stated as Theorem 1.1.31 in arXiv:1609.07476](https://arxiv.org/pdf/1609.07476#page=12), the log asymptotic subrank is at least this common entropy. Put $A=(2m(m-1))^{1/3}$ and $B=(rs)^{2/3}$. At $p=A/(A+B)$ the displayed expression is $3\log_2(A+B)$.

To see the implication for exact restrictions, apply the three maps to different copies of the same input. The $k$-th power of the product is obtained as the constant term of a polynomial of degree at most $6k$. Interpolation at $6k+1$ distinct nonzero parameters is a sum of local images, with each scalar absorbed on one side. A generic tensor restricts to the size-two diagonal by using the original pencil on two matched indices and separating the distinct slice coefficient vectors. Hence $\lceil\log_2(6k+1)\rceil$ extra copies supply a common diagonal selector for interpolation. Taking roots of order $3k+O(\log k)$ proves the result. The argument does not assume multiplicativity of asymptotic subrank.

## 3. Comparison at finite dimensions

For the choices in the statement, $s\le r+2$ and $rs\ge n-2-r$. Both $m$ and $rs$ are $n-O(\sqrt n)$. For $n\ge1000$ we have $m-1\ge0.93n$ and $rs\ge0.96n$, so the bound exceeds $2n^{2/3}$ (the two coefficients exceed 1.19 and 0.97 by cubing). This beats every parameter choice in #4705.

For a comparison below this range, the entire family in #4705 is bounded above by
$$
 \max_{1\le j<n}\left\{(n-j)^{2/3}+\min(j^2,n-1)^{2/3}\right\},
$$
taking $j$ to be the larger of the old corner dimensions. The [integer test](pencil.py) encloses cube roots by units of $10^{-12}$ and verifies strict improvement over this envelope for **every $37\le n\le1000$**. For instance at $n=100$ the new bound exceeds 43.5721 and the old envelope is below 41.4835. No uniform improvement for smaller formats is claimed.
