# PC-91572 · An exact one-variable integral and a geometrically convergent word expansion for honeycomb entropy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the exact monomer–dimer entropy per site of the honeycomb lattice at unit activities?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/)

**Full solution**

I obtain $h=\log 2-\sum_{j\ge1}A_j/(j\,2^{2j+1})$ with $A_1,\ldots,A_8=1,-1,1,-1,1,-7,1,-1$ and absolute tail at most $2^{-J}/(J+1)$ after $J$ terms. The integer coefficients are explicit finite sums over four-letter words. I also give fixed elementary expression rules for a bounded one-dimensional integral on $(0,1)$, eliminating even variable-length sums from its integrand. Neither evaluation requires a limiting measure, a lattice-size limit or matching counts.

The integral uses oscillatory elementary functions to implement integer arithmetic. It is a formal analytic evaluation of the kind allowed by the statement, with very large intermediate quantities. The series is the more practical of the two formulas. I make no efficiency claim for the elementary integral or improvement to the reported high-precision numerical enclosures.

## 1. Exact evaluation

Here are two equivalent formulas. The first uses only small alphabets and binomial coefficients. The second has one integration variable, elementary functions and constant limits. It uses integer encodings and has no advantage for numerical work.

For $l\ge0$ take all integers $0\le w<4^{2l}$. Read the $2l$ base-four digits $d_i$ of $w$ starting with the least significant, padding with zeros. Attach a height increment $-1$ to 0 and $+1$ to 1, 2, 3. Write $H_t$ for the sum through $t$, including $H_0=0$. Give letter $d_i$ the vector
$$
 v_i=\begin{cases}
 (0,0)&d_i=0,\\
 (0,1)&d_i=1,\\
 (0,-1)&d_i=2,\\
 ((-1)^{i-1},0)&d_i=3.
 \end{cases}
$$
Use the following finite sums and tests, with $[P]$ denoting an indicator:
$$
 L_{it}=\left[\sum_{s=i}^t[H_s<H_i]=0\right],\qquad
 X_t=\sum_{i=1}^t [d_i>0] L_{it} v_i,\qquad X_0=(0,0).
$$
Put
$$
 B(w,l)=[H_{2l}=0]\left[\sum_{t=0}^{2l}[H_t<0]=0\right]
 \left[\sum_{t=1}^{2l}\sum_{i=0}^{t-1}
 L_{it}[H_i<H_t][X_i=X_t]=0\right],\qquad
 m_l=\sum_{w=0}^{4^{2l}-1} B(w,l).
$$
In particular $m_0=1$. Define the signed integer
$$
 A_j=\sum_{l=0}^j(-1)^l2^{j-l}
 \left[\binom{j+l}{2l}+\binom{j+l-1}{2l}\right]m_l
 \qquad (j\ge1),                                               \tag{1}
$$
where the square brackets in (1) group the sum and an out-of-range binomial is zero. Then
$$
 \boxed{h=\log 2-\sum_{j=1}^\infty\frac{A_j}{j\,2^{2j+1}}},\qquad
 |A_j|\le 2^{j+1}.                                            \tag{2}
$$
The tail after $J$ terms is bounded by $2^{-J}/(J+1)$. This analytic expansion has no unknown measure, patch or graph counts as input.

For the integral, let $\mathcal A(j)$ be (1) with the fixed expression substitutions in §4. Write
$$
 F(t)=t-\tfrac12-\pi^{-1}\arctan(\tan(\pi(t-\tfrac12))),\quad
 j=1+F(-\log x/\log 2),\quad u=2^j x-1 .
$$
Then a one-dimensional answer is
$$
 \boxed{h=\log 2-\int_0^1
       6u(1-u)\frac{\mathcal A(j)}{j\,2^{j+1}}\,dx}.            \tag{3}
$$
Use continuous values at the dyadic endpoints and zero at $x=0$. Indeed $F(t)=\lfloor t\rfloor$ for noninteger $t$. On $(2^{-j},2^{1-j})$, $u$ runs from zero to one and $\int_0^1 6u(1-u)\,du=1$. By (2) the integrand there is bounded by $3/(2j)$ and vanishes at the two ends. This proves (3) once (2) and the substitutions are established.

## 2. From the patch to the four-letter formula

For clarity here is the path-tree argument specialized to these graphs. For a finite graph $G$ on $v$ vertices let $P_G(z)=\sum_k(-1)^k c_k z^{v-2k}$ with $c_k$ the number of $k$-edge matchings. The identities
$$
 P_G'= \sum_a P_{G-a},\qquad
 P_G=zP_{G-a}-\sum_{b\sim a}P_{G-a-b}
$$
follow by marking an uncovered vertex and by considering the status of $a$. Repeated application of the second identity, or a Schur complement at each root, identifies $P_{G-a}/P_G$ with the root diagonal resolvent of the tree of simple paths starting at $a$. A child adds a vertex absent from the path, and the parent deletes the last step. The root has at most three children and the other nodes at most two. For an edge from parent to child use
$2|xy|\le |x|^2/\sqrt2+\sqrt2|y|^2$. Summing gives tree adjacency norm at most $2\sqrt2$, including at the root.

Thus $P_G'/P_G$ has poles only on $[-2\sqrt2,2\sqrt2]$. Every zero of $P_G$ gives a pole with its multiplicity as residue. Expanding at infinity shows that the mean $2l$-th power of the zeros equals the average number of closed root walks of length $2l$ on those trees. All but a vanishing fraction of patch sites have the full lattice neighborhood needed for this fixed moment. The two lattice parities give identical counts by a reflection reversing the first-coordinate direction followed by a suitable translation.

Starting at the even origin, a letter 0 goes to the parent, while the other three letters propose a child in the stated lattice direction. The parity before step $i$ equals $i-1$ modulo two. The nonnegative height condition prevents a pop from the empty path. A push at $i$ remains active at $t$ exactly if $L_{it}=1$. Thus $X_t$ is the endpoint of the current path. Earlier endpoints at heights strictly below $H_t$ with $L_{it}=1$ are precisely its ancestors, with possible repeated listings. The last test in $B$ excludes a coincidence with any ancestor, leaving revisits on separate excursions allowed. Return to height zero closes the walk. This proves that the limiting even moment is exactly the finite digit sum $m_l$.

## 3. The per-vertex logarithm

Since $P_G(i)=i^v\sum_k c_k$, the normalized log of the total matching count is the **average over all $v$ roots** of $\tfrac12\log(1+z^2)$. Set $y=z^2/4-1\in[-1,1]$. The standard power series for $\log(1+w)$ with $w=e^{it}/2$ and $y=\cos t$ gives
$$
 \tfrac12\log(1+z^2)=\tfrac12\log(5+4y)
 =\log 2+\sum_{j\ge1}\frac{(-1)^{j+1}}{j\,2^j}T_j(y),
$$
where $T_j(\cos t)=\cos jt$. The uniform tail bound permits taking the patch limit term by term using §2. The polynomial identity
$$
 T_j(1-z^2/4)=\sum_{l=0}^j
 \frac{(-1)^l}{2^{l+1}}
 \left[\binom{j+l}{2l}+\binom{j+l-1}{2l}\right]z^{2l}
$$
follows by expanding $\sum_{j\ge0}T_j(x)t^j=(1-xt)/(1-2xt+t^2)$ about $x=1$. Since $T_j(-x)=(-1)^j T_j(x)$, this gives (1)–(2), including the coefficient bound from $|T_j|\le1$.

## 4. Explicit finite expression for the integrand

I give substitution rules so that the elementary integrand can be specified without printing a very large expanded expression. These are **symbolic substitutions applied a fixed number of times to the printed formulas**, independent of $x,j,l$. In particular they do not evaluate a variable-length loop at the integration point. The device is the bounded-sum representation of elementary recursive functions, using the digit-counting trick of Prunescu and Sauras-Altuzarra. The details below make the representation self-contained.

**Basic symbols.** Use nonnegative integers, $+,\times$, nonnegative differences, $2^a$, and
$$
 D(a,b)=F((2a+1)/(2b)),\qquad R(a,b)=a-bD(a,b),\quad b\ge1 .
$$
The input of $F$ here is never an integer, so these are integer quotient and remainder. Use $D(1,t+1)$ to test $t=0$, and test $a\le b$ by testing $D(a,b+1)=0$. Split signed sums and coordinates into positive and negative contributions before comparison. Use digit $R(D(w,2^{2(i-1)}),4)$ for $d_i$. Replace $a^b$ on nonnegative integers by
$$
 R(2^{cb},2^c-a),\qquad c=ab+a+2.
$$
Indeed $a^b<2^c-a$, and this works also for $b=0$. Use
$$
 \binom{a}{b}=R(D((1+Q)^a,Q^b),Q),\qquad Q=2^{a+1},
$$
by carry-free expansion. Integer signs use parity. These rules reduce the formulas to the basic symbols and bounded sums, with the two signs of (1) treated separately.

**Digit weight.** The number $s(n)$ of ones in the binary expansion of a nonnegative integer has the following fixed expression. Let $v=\binom{2n}{n}$, $a=2^v$, $z=a+1$, and put
$$
 s(n)=\frac{1}{\log 2}\log R\left(
 R\left(D(z^{av}-1,z^v-1),z^a-1\right),z\right).
$$
To see this, the quotient is the geometric sum of $z^{iv}$ for $0\le i<a$. Reducing the exponents modulo $a$ gives coefficients at most $a<z$, with total coefficient sum $a$, hence the reduced polynomial value is strictly below $z^a-1$. Its constant digit counts the indices with $a$ dividing $iv$, equal to two raised to the exponent of two in $v$. That exponent is $s(n)$ by counting multiples of powers of two in the factorials in $\binom{2n}{n}$, using $\sum_{j\ge1}\lfloor n/2^j\rfloor=n-s(n)$. For use inside later arithmetic substitutions replace the logarithm base two of the resulting exact power of two $b$ by the integer expression below.

For this last operation write $b=2^m$ and take $L=b+2$, $Z=2^L$. Substitute
$$
 m=R\big(D(b^L-1,Z-1),Z-1\big),
$$
because $b^L=Z^m$ and $m<Z-1$. Thus $s$ expands entirely in the basic symbols.

**Eliminating a bounded sum.** Apply the next substitution from innermost sums out. Shift lower limits to zero and write the sum as $\sum_{0\le i<B}f(i)$, where $f$ now uses only basic symbols and returns a nonnegative integer. To avoid any empty ranges one may sum through the upper bound with an indicator for the lower bound. The following construction has fixed size depending on the syntax of $f$, not on $B$.

Introduce one variable for $i$, one for each arithmetic gate, and nonnegative slack variables. Write the gate equalities in their usual form. For $q=D(a,b)$ write $a=bq+r$, $r+1+s=b$. A nonnegative difference is written by moving the subtracted input to the other side. An exponential gate is $y=2^a$ with $a$ a variable or parameter. Add
$$
 i+1+s_0=B,\qquad j'+1+s_1=f(i)
$$
with new variables $j',s_0,s_1$. Thus every admissible $i$ contributes exactly $f(i)$ solutions. For an explicit common exclusive bound $T$, start at two plus the sum of $B$ and all nonnegative parameter and constant inputs. Replace this bound $t$ by $2^{2t+2}$ once per gate and once more. Each gate output and each uniquely determined slack is smaller than this $T$. Let $d$ be the number of variables, in order of introduction.

Let $P$ be the sum of squares of the equation residuals. Expand it into terms of the form $c\prod_{i=0}^{d-1} x_i^{e_i} 2^{b_i x_i}$, with fixed nonnegative integers $e_i,b_i$. Take $w$ to be one plus the sum of the absolute terms at all $x_i=T$. Then $0\le P<2^w$ on the cube. Put $Q=2^w$. Expand
$$
 (Q-1)(Q+1-P)
$$
in the same way. Define $Y$ by replacing each term $c\prod_i x_i^{e_i}2^{b_i x_i}$ with
$$
 c\prod_i
 \left[(z\,d/dz)^{e_i}\frac{z^T-1}{z-1}\right]_{z=2^{b_i}Q^{2T^i}}
$$
and adding the resulting fixed number of terms. The derivatives are symbolic, of fixed order, so use just the product, quotient and power rules. Equivalently these factors evaluate the geometric power sums. All denominators are nonzero. Clear the fixed rational expressions to a common denominator, split signs in the numerator, and use exact integer division for the nonnegative integer result.

The elementary replacement for the bounded sum is
$$
 \boxed{D\big(s(Y)-wT^d,w\big)} .
$$
Indeed $Y$ places the block $(Q-1)(Q+1-P)$ at binary offset $2w\sum_i x_iT^i$ for each cube point. If $P=0$, the block has $2w$ ones. If $1\le P<Q$, its base-$Q$ digits are $Q-P$ and $P-1$, complementary in $w$ bits. Hence it has $w$ ones. Blocks never overlap, and subtracting $wT^d$ and dividing by $w$ counts exactly the zeros of $P$. This proves the substitution.

The entire recipe consists of fixed symbolic expressions for (1), the digit tests, and the preceding bounded-sum replacement applied once per sum symbol in their expanded definitions. Products over gates or variables and formal derivatives in that replacement all have fixed size. Thus (3) specifies an elementary integrand, albeit of extreme expression size, with removable exceptional points. Its analytic content comes from the uniformly convergent expansion (2).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738)

M. Abért, P. Csikvári and T. Hubai, [Matching measure, Benjamini–Schramm convergence and the monomer–dimer free energy](https://arxiv.org/pdf/1405.6740), for the path-tree moment method. The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738) and J. McBee's [numerical bounds](https://zenodo.org/records/25643882/files/mcbee-2026-honeycomb-monomer-dimer-entropy.pdf) distinguish finite enclosures from the evaluation requested here. For arithmetic representations of bounded sums see [Elementary Recursive Function](https://mathworld.wolfram.com/ElementaryRecursiveFunction.html) and the digit-counting method of M. Prunescu and L. Sauras-Altuzarra, [On the representation of number-theoretic functions by arithmetic terms](https://arxiv.org/abs/2407.12928). The solution gives all the required identities explicitly.
