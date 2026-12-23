# A large slice and a full corner for generic tripartite tensors

For [PC-90536](https://github.com/OpenRSI-Foundation/physics-commons/issues/3858), let $T$ be generic in $(\mathbb C^n)^{\otimes3}$. For positive integers $m,r,s$ satisfying

$$m+r\le n,\qquad m+s\le n,\qquad rs+1\le n,$$

we prove

$$\boxed{\widetilde Q(T)\ \ge\ m^{2/3}+(rs)^{2/3}.}$$

This gives $(2-o(1))n^{2/3}$ and strictly improves the applicable lower bounds in the question for every $n\ge4$. For instance the bounds at 4, 5 and 10 are $2\cdot 2^{2/3}$, $3^{2/3}+4^{2/3}$ and $7^{2/3}+9^{2/3}$, respectively. We do not improve the cited bound at 3 or decide equality with $n$.

The starting point is the proposal's scalar-plus-pair degeneration. We replace the scalar by an entire rectangular corner. Transversality supplies both the required rank drop and the independent corner slices.

## 1. The rank drop holds on a Zariski open set

Label parties $A,B,C$. Retain $1+rs$ slices on $A$, of shape $(m+r)\times(m+s)$ on $B,C$. This projection is surjective on tensor spaces. Denote the slices by $M_0,M_1,\ldots,M_{rs}$. Look for coefficients $a$ for which $M=M_0+\sum a_i M_i$ has rank $m$ with invertible leading $m\times m$ block $U$. In block notation the conditions are

$$M=\begin{pmatrix}U&V\\ W&Z\end{pmatrix},\qquad F=Z-WU^{-1}V=0.$$

At the tuple with $M_0$ equal to the identity on the first block and zero elsewhere, and $M_i$ the $rs$ matrix units in the bottom-right block, $a=0$ works and the Jacobian of $F$ in $a$ is the identity. By the complex implicit function theorem the tuples admitting a solution with this Jacobian invertible contain a Euclidean open neighborhood. Their set is constructible by projection (clear denominators and keep both determinants nonzero). It is Zariski dense and so contains a nonempty Zariski open subset.

At such a solution, replace the first slice by $M$. Perform block elimination with left multiplier having lower-left block $-WU^{-1}$ and right multiplier having upper-right block $-U^{-1}V$, both otherwise identity. The corner of each transformed $M_i$, $i>0$, is exactly the differential of the Schur complement in direction $M_i$:

$$\delta Z-\delta W U^{-1}V-WU^{-1}\delta V+WU^{-1}\delta U U^{-1}V.$$

Thus these corners form a basis. Normalize the pivot to $I_m$ and change the remaining $A$ basis so that the corners become matrix units. No constraints are imposed on the other entries of the remaining slices.

## 2. Two blocks on disjoint local spaces

Scale the first slice by $t^{-2}$ and the first $m$ rows and first $m$ columns by $t$. The pivot survives, its three other blocks vanish identically, and each nonpivot slice retains only its corner at degree zero. All positive degrees are at most two.

Write $E_{XY}(d)$ for a maximally entangled pair of dimension $d$ on $X,Y$ with trivial third party. The constant term is the direct sum

$$D_A=E_{BC}(m)\ \oplus\ \big(E_{AB}(r)\otimes E_{AC}(s)\big).$$

In the second block the labels on $A,B,C$ are $(i,j),i,j$. The same input admits both cyclic variants $D_B,D_C$, since there are only three open conditions and the ambient space is irreducible. The restrictions can differ from copy to copy. Permuting the three parties of an input tensor is unnecessary.

## 3. Exact extraction from many copies

Here is a direct argument that accounts for approximation and multiplicities. It also follows from spectral duality in [Christandl, Vrana and Zuiddam, Proposition 1.6](https://arxiv.org/pdf/1709.07851) by multiplying the three cyclic inequalities and using Hölder's inequality.

Apply each of the three degenerations to $k$ copies. In the product of the constant terms retain exactly $j$ choices of the first summand in **each** orientation. The blocks are locally disjoint. There are $\binom{k}{j}^3$ direct summands, each consisting of three pairs around a triangle, each pair of dimension

$$D=m^j(rs)^{k-j}.$$

Indeed the pivot contributes $m^j$ once to each edge and the other two orientations contribute $r^{k-j}$ and $s^{k-j}$. This triangle is the square matrix multiplication tensor. It restricts to a diagonal of size $D^{2-o(1)}$, as recalled below.

All these constant terms can be obtained **exactly** with $O(\log k)$ extra input copies. The product of the $3k$ scaled tensors is a polynomial of degree at most $6k$. Interpolate the constant term at $6k+1$ distinct nonzero points. The sum of these local images is a restriction of $6k+1$ direct copies, by absorbing each scalar on one party. A generic tensor has subrank at least two already by restricting to a generic two-slice $2\times2$ pencil with invertible first slice and distinct generalized eigenvalues. Thus $\lceil\log_2(6k+1)\rceil$ extra copies supply the required diagonal selector. This explains why a limiting operation causes no exponential loss.

Choose $j$ maximizing $\binom{k}{j}m^{2j/3}(rs)^{2(k-j)/3}$. This is at least $(m^{2/3}+(rs)^{2/3})^k/(k+1)$ by the binomial theorem. Since $\log D=O(k)$, taking the root of order $3k+O(\log k)$ in the resulting subrank bound proves the claim. Bounded $D$ incurs at most a constant loss.

### Triangle extraction detail

Write the triangle terms as $(x,y),(y,z),(z,x)$ with labels from 0 to $D-1$. Take a set $P\subset[1,\lfloor D/4\rfloor]$ of $D^{1-o(1)}$ integers with no nonconstant three-term progression. Keep edges satisfying $y-x\in P$, $z-y\in P$, $z-x\in2P$ (dilates). Then $y-x=z-y$ is forced, so any edge determines the whole term. At least $\lfloor D/2\rfloor |P|$ terms survive and they are diagonal after relabeling.

For completeness, use Behrend's sphere construction. With $h=\lfloor\sqrt{\log D}\rfloor$ for large $D$, choose the largest integer $b$ with $(2b)^h\le D/4$. Use $h$ digits from $0$ through $b-1$ in base $2b$. Group by squared Euclidean norm of the digit vector. The largest class has size at least $b^h/(1+h b^2)=D^{1-o(1)}$. Translate the numbers by one. A progression would hold digitwise before translation by absence of carries, and strict convexity on a sphere forces it to be constant.

## 4. Comparison and checks

Take $r=\lfloor\sqrt{n-1}\rfloor$, take $s=r+1$ if $r(r+1)\le n-1$ and otherwise $s=r$, and set $m=n-s$. Then $m,rs=n-O(\sqrt n)$. For $n\ge16$, $m,rs\ge n/2$ (use $r^2\ge n-2\sqrt{n-1}$). Hence the bound is at least $2^{1/3}n^{2/3}$, strictly exceeding both $1+(n-1)^{2/3}$ and $\sqrt{3n-2}$. For $4\le n\le15$ the included integer comparisons close the finite range, using the [exact generic single-copy formula](https://arxiv.org/pdf/2408.07550).

Run **python3 check.py**. It brackets each two-thirds power using integer cubes in units of $10^{-12}$, verifies strict comparisons for $4\le n\le10000$ and tests the pivot-slice construction and scaling support through 35. The generic and asymptotic steps are proved above.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. See the [redacted original session record](trace/session_trajectory_redacted.jsonl), [trajectory notes](trace/log.md), and standalone [`check.py` event record](trace/events.jsonl).
