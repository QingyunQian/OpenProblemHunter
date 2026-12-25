# Linear quantum phase-query lower bound for full rank versus half rank with polynomial conditioning

All three questions for the real dyadic phase oracle, with no upper bound on its chosen precision.

For all sufficiently large $`n`$, even with $`\Delta_n=n^{-16}`$ the promised rank test needs more than $`\lfloor(\lfloor n/2\rfloor-(n\bmod 2))/2\rfloor/2`$ queries. The proof represents the response of a full-rank Gaussian product on all low-rank Fourier modes by a signed combination of half-rank responses with total variation below 1.02.

## 1. Low Fourier rank

Write $`n=2m+e`$ with $`e\in\{0,1\}`$, $`r=\lfloor(m-e)/2\rfloor`$, $`b=m-r`$. Let $`p(A)`$ be the probability of reporting full rank. A $`T`$-query algorithm on any of the stated grids has acceptance probability in the finite linear span of

```math
\exp(2\pi i\operatorname{tr} F^\mathsf{T} A),\qquad \operatorname{rank} F\le 2T.
```

Indeed in the density matrix each query adds a rank-one frequency on the ket and subtracts another on the bra. Input-independent operations are linear on density matrices, with classical records included. This covers intermediate measurements, inverse queries and controlled skips. The precision is fixed in advance, so arbitrary input-independent mixing still uses a fixed finite frequency list. The same oracle formula on all real matrices guarantees $`0\le p\le1`$ even outside the promise. A worst-case bounded algorithm can be stopped at its query budget on every input.

## 2. A common interpolation formula

Take distinct positive numbers $`x_1,\dots,x_m`$. For $`|S|=r`$ set

```math
w_S=\prod_{i\in S,\,j\notin S}\frac{x_i}{x_i-x_j}.
```

For any polynomial $`P`$ of degree at most $`r`$ with $`P(0)=1`$,

```math
1=\sum_{|S|=r}w_S\prod_{j\notin S}P(x_j). \tag{1}
```

In the Vandermonde matrix with rows indexed by the nodes and columns of degrees zero to $`m-1`$, replace the first $`b`$ monomials by $`z^jP(z)`$ for $`0\le j<b`$. Degrees are at most $`m-1`$ and the coefficient change is triangular with unit diagonal. Expand the determinant in the last $`r`$ columns. Selecting rows $`S`$ gives the Vandermonde on $`S`$ times $`\prod_{i\in S}x_i^b`$, times the complementary Vandermonde and the indicated product of $`P`$ values, with the row-shuffle sign. Dividing by the original Vandermonde leaves exactly (1), as one sees by ordering the complementary rows first. In particular $`\sum w_S=1`$.

Use independent real standard Gaussian $`n\times n`$ matrices $`G,H`$. For a subset $`S`$ let $`D_S`$ be diagonal, with two entries $`\sqrt{x_i}`$ for every included node and two zeros for every omitted one. Append a single unit entry if $`e=1`$. Put

```math
A_S=cG D_S H^\mathsf{T},\quad c=(400n^3)^{-1}.
```

Denote the full set by $`*`$, so $`A_*`$ has full rank almost surely and every $`A_S`$ in (1) has rank at most $`2r+e\le m`$.

For a node $`x`$, a single outer product contributes a Fourier factor $`\det(I+4\pi^2 c^2 x FF^\mathsf{T})^{-1/2}`$ by first averaging one Gaussian vector, then integrating the resulting Gaussian quadratic form. Each pair contributes $`1/P_F(x)`$ with $`P_F(z)=\det(I+4\pi^2 c^2 z FF^\mathsf T)`$. This polynomial has degree at most $`\operatorname{rank} F`$ and unit constant term. Divide (1) by the product of all $`P_F(x_i)`$ and include the identical odd-column factor on both sides. For $`2T\le r`$, linearity gives exactly

```math
\mathbb E p(A_*)=\sum_{|S|=r}w_S\,\mathbb E p(A_S). \tag{2}
```

This equality is frequency by frequency with no precision-dependent approximation error.

## 3. An absolute weight bound at polynomially separated scales

Use the two sets of nodes

```math
A=\{i^2:1\le i\le r\},\qquad B=\{\delta/j^2:1\le j\le b\},\qquad \delta=1/4096.
```

Identify subsets with their node values. First $`1\le w_A\le\exp(8\delta)`$ by $`-\log(1-u)\le2u`$ for $`u\le1/2`$ and $`\sum i^{-2}<2`$. For an exchange $`S=(A\setminus I)\cup J`$ with $`|I|=|J|=l>0`$, set $`C=A\setminus I`$, $`D=B\setminus J`$. The ratio of absolute minors in (1) gives

```math
\frac{|w_S|}{w_A}=
\frac{\prod_{y\in J} y^b}{\prod_{x\in I} x^b}
\frac{\prod_{a\in C,y\in J}(a-y)}{\prod_{a\in C,x\in I}|a-x|}
\frac{\prod_{z\in D,x\in I}(x-z)}{\prod_{z\in D,y\in J}|y-z|}.
```

The two internal Vandermondes on $`I,J`$ cancel. Bounding the cross-gap differences above by the larger node gives

```math
\frac{|w_S|}{w_A}\le
\prod_{x\in I}\left(x^{-l}\prod_{a\in C}\frac a{|a-x|}\right)
\prod_{y\in J}\left(y^l\prod_{z\in D}\frac y{|y-z|}\right).
```

Completing either inner product to the entire cluster except its own node gives at most 2, since on $`1,\dots,h`$ the completed product is

```math
\prod_{k\ne i}\frac{k^2}{|k^2-i^2|}=
\frac{2(h!)^2}{(h-i)!(h+i)!}\le 2.
```

For the small cluster use reciprocal coordinates. Undoing the completion in the product over $`I`$ costs $`\prod_{x<x'\in I}(x-x')^2/(xx')\le\prod_{x\in I}x^{l-1}`$ because $`x,x'\ge1`$. In $`J`$ it costs at most $`\prod_{y\in J}(\delta/y)^{l-1}`$ by the same reasoning on $`\delta/y`$. Thus

```math
|w_S|/w_A\le\prod_{x\in I}(2/x)\prod_{y\in J}(2y\,\delta^{l-1}).
```

Summing and bounding elementary symmetric functions by powers of the sum divided by factorials gives

```math
\sum_S |w_S|\le e^{8\delta}\sum_{l\ge0}\frac{(16\delta)^l}{(l!)^2}\le e^{24\delta}<1.02. \tag{3}
```


## 4. Promise and separation

With probability at least $`1-2/400`$ both Frobenius norms are at most $`20n`$ by Markov's inequality. Since $`\|D_S\|\le n`$, every entry of every resulting matrix is then at most one in absolute value. For each square Gaussian matrix the distance of a given column from the span of the others has law $`|N(0,1)|`$, conditionally on those others. Except with probability at most $`1/1000`$ per matrix, all distances exceed $`1/(1000n)`$ by a union bound. Each row of the inverse has norm the reciprocal distance, by duality to the columns. Bounding its operator norm by the Frobenius norm gives least singular value at least $`1/(1000n^{3/2})`$ for the original matrix. Since the smallest full diagonal entry is at least $`1/(64n)`$, on the joint good event

```math
s_{\min}(A_*)\ge (400\cdot64\cdot10^6\, n^7)^{-1}\ge n^{-16}
```

for all sufficiently large $`n`$. Total bad probability is below 0.01.

Correctness implies $`\mathbb E p(A_*)\ge0.99(2/3)`$ whereas every expectation on the right of (2) is at most $`1/3+0.01`$. By nonnegativity and (3) their signed sum is at most $`1.02(1/3+0.01)`$, a contradiction. This proves $`2T>r`$, giving a linear lower bound with the requested inverse-polynomial promise.

## Context and sources

I use the low Fourier rank principle of the real matrix query literature. The new construction pairs Gaussian columns to produce reciprocal polynomials and uses complementary Vandermonde minors to interpolate between the full-rank and half-rank laws. Two clusters of square and reciprocal-square nodes keep both the signed mass and the conditioning under control.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12195) · [arXiv 2102.11349](https://arxiv.org/abs/2102.11349) · [arXiv 2609.09035](https://arxiv.org/abs/2609.09035) · [arXiv 2609.05679](https://arxiv.org/abs/2609.05679)
