# Linear angular bandwidth separates all finite point clouds at correlation order M

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Answer to PC-91229. Yes.** For the single-center family in the question one may take
$$
                       C=36.
$$
In particular, together with the ring lower bound in the proposal this gives $\ell_{\max}^{\rm crit}(M)=\Theta(M)$. The constant below is conservative. The proof uses arbitrary couplings including pseudoscalars, and never requires more than $M$ factors. There is no bound here on the cost of expanding the resulting invariant.

## 1. Work with labeled slots before summation

Take two clouds $U,V$ to separate. Different radial multisets are detected by a continuous radial function at degree zero. Otherwise fix an ordered list of their radii $r_1,\ldots,r_M$ and let $x_i\in S^2$ denote an angular variable in slot $i$. Use a radial function per distinct radius that is one there and zero at the other radii of this pair. Write $[P](W)$ for the sum of a rotationally invariant tuple polynomial $P$ over independent choices of one direction from shell $r_i$ of $W$ in each slot.

**Bandwidth rule.** If the degree in each vector $x_i$ is at most $b$, then $[P]$ belongs to the stated family at $(M,b)$. On the sphere polynomial restrictions of degree through $b$ are in the direct sum of real harmonics through $b$, by the harmonic decomposition into powers of $|x|^2$ times harmonic polynomials. Expand separately in the $M$ slots. Each block for fixed angular degrees is invariant, since the projections commute with rotations. Its coefficient tensor is a linear combination of the permitted scalar couplings (identify each real representation with its dual). The independent sums give exactly the product of shell multipoles with that coefficient. A finite list of radial selectors, identity channel mixing and the corresponding real readout coefficients suffice. Any fixed positive radial envelope can be divided out. No intermediate angular-momentum truncation beyond the problem's definition is used.

Insert
$$
 B(x)=\prod_{i<j:\ r_i=r_j}(1-x_i\cdot x_j).
$$
It costs at most $M-1$ degrees per slot and makes every repeated choice zero. On the remaining tuples, all shell-respecting enumerations of the cloud, it is strictly positive and constant for that cloud. This is how we can work on permutations without converting an injective sum to lower-order powers with large degrees. For $M=1$ there is nothing more to separate.

## 2. Row data and an exact selector

For a slot define its tag $T_i$ to consist of its radius and the coefficients of the monic polynomial
$$
                  p_i(t)=\prod_{j\ne i}(t-x_i\cdot x_j).
$$
The tag costs at most $M-1$ in its own slot and at most one in every other slot. Its multiset is independent of the enumeration. For indeterminates $z_0,z$, the tuple polynomial
$$
                  B(x)\prod_i (z_0+z\cdot T_i)
$$
has separate degrees at most $3(M-1)$. Its sum is a positive constant times the product of these monic linear forms on the cloud. If the tag multisets differ the summed polynomials differ by unique factorization, even if the two constants differ. Some real specialization separates. Hence assume the two multisets agree. In particular an inner product incident to any point of a given tag lies in a fixed set of at most $M$ numbers, including 1 if needed.

If $U$ is on one line through the origin, its tags have only roots $1,-1$, so $V$ is on a line too. In the order of $U$ impose $x_1\cdot x_j=u_1\cdot u_j$ using the product of $(1+(u_1\cdot u_j)(x_1\cdot x_j))/2$ for $j>1$, where $u_i$ denote the **unit** directions of $U$. Together with $B$ this detects the entire signed configuration up to a proper rotation, even across different radii.

Otherwise choose a union of whole tag classes in $U$ as follows.

* If one class contains a nonparallel pair, take just that class. Its points are distinct directions on one shell.
* If all classes are collinear individually, take two with nonparallel axes. Each contains at most two points since its radius is fixed.

Let $A$ be the set of one or two chosen tags, $k$ the number of selected points, and enumerate $U$ with these points first. We are free to choose the radius list in this order. Thus $2\le k\le M$. Use the invariant
$$
             H(x)=\prod_{i>k}\prod_{\tau\in A}\|T_i-\tau\|^2 .
$$
It is positive precisely when the first $k$ slots exhaust the selected points, on *either* cloud after removing repetitions. Indeed all chosen tags must be absent outside and their total multiplicity is $k$. The cost in one variable is at most $4(M-1)$ from its own tag and $4(M-1)$ from all other tags. This complement test avoids interpolating among $M$ different row polynomials at a single point.

## 3. Lock the selected configuration by overlapping frames

Order the selected points so consecutive directions are nonparallel. In a single shell the forbidden pairs form a matching. For two or more antipodal pairs list one member of each, then their negatives in the same order, then unpaired points. For one pair put a third point between its members. The two-point case was chosen nonparallel. In the two-class case alternate the two axes (class sizes are one or two).

Let $D$ be the union of the roots in the chosen tags, with 1 included. Its size is at most $2M$. For edges $1\le i<j\le k$ with $j-i\le2$ impose the target dot product $a=u_i\cdot u_j$ by
$$
                  \prod_{b\in D\setminus\{a\}}
                        \frac{x_i\cdot x_j-b}{a-b}.
$$
For candidates surviving $BH$, these are exact zero-one tests. Each slot meets at most four edges. For each consecutive triple with $h=\det(u_i,u_{i+1},u_{i+2})\ne0$ multiply also by
$$
                  \frac{h+\det(x_i,x_{i+1},x_{i+2})}{2h}.
$$
On the preceding edge constraints the determinant is $\pm h$ by its Gram determinant. When $h=0$ it is automatically zero. Denote the combined product by $F$. It costs at most $4(2M-1)+3$ per slot.

Every surviving selected tuple is exactly $(R u_1,\ldots,Ru_k)$ for some $R\in SO(3)$. The first ordered pair fixes $R$ uniquely. Given two successive directions, the next one's inner products with them and its component along their cross product determine it. Induction proves the assertion, including coplanar triples. In particular $BHF$ is nonnegative on all the tuples under consideration.

## 4. Count the competing rotations

Let $\mathcal R$ consist of the rotations taking the selected labeled configuration to the selected set of $V$ with the required radii, in some order. There are at most $6k$ such rotations. In the two-class case $k\le4$ and there are at most $k(k-1)$ ordered images of the first pair. The same argument suffices at $k=2$.

For one class and $k\ge3$, take a closest pair in Euclidean distance on the unit sphere. It is nonparallel. If no rotation of the selected set exists there is nothing to count. Otherwise this fixed pair must go to an ordered closest pair of the other set. There are at most six closest neighbors per point. They lie on the circle at the fixed chord distance $a$ from the given point on the sphere, a circle of radius at most $a$. Mutual distances at least $a$ require central angular spacings at least $\pi/3$ on that circle. An ordered nonparallel pair fixes a proper rotation. This proves the bound without any generic-position assumption.

## 5. Exclude every competing extension using distributed frames

If $\mathcal R$ is empty the construction already separates. Otherwise for each $R\in\mathcal R$, choose an unselected point of $V$ of radius $s_R$ and direction $v_R$ for which $(s_R,R^{-1}v_R)$ is **absent** from $U$. Such a point exists since $RU\ne V$, the cardinalities agree, and the selected parts match bijectively. This also handles $k=M$, when necessarily $\mathcal R$ is empty.

Assign rotations as evenly as possible to the $k-1$ consecutive frame edges. For $k=2$ at most two rotations occur. For $k\ge3$ each edge receives at most $\lceil 6k/(k-1)\rceil\le9$. Every selected slot participates in at most 18 assignments. If $R$ is assigned to edge $(i,i+1)$, write
$$
 R^{-1}v_R=a_Ru_i+b_Ru_{i+1}+c_R(u_i\times u_{i+1}).
$$
These are fixed real coefficients. Set
$$
 w_R(x)=a_R x_i+b_R x_{i+1}+c_R(x_i\times x_{i+1}),\qquad
 Q_R(x)=\prod_{j>k:\ r_j=s_R}(1-w_R(x)\cdot x_j).
$$
On any tuple surviving the selected-frame constraints with orientation $S$, we have $w_R=S R^{-1}v_R$, a unit vector. Hence every factor is nonnegative. If this tuple is from $V$, then $S\in\mathcal R$ and $Q_S$ vanishes. On the designated tuple of $U$, $S=I$, and *all* factors are positive by the choices of missing points. Thus
$$
                  \left[B H F\prod_{R\in\mathcal R} Q_R\right](U)>0,
 \qquad           \left[B H F\prod_{R\in\mathcal R} Q_R\right](V)=0.
$$
Only the selected frame is rotated in the definition of a witness. The unselected labels need no ordering within a shell. The cross product is allowed precisely because the group is $SO(3)$.

## 6. Degree certificate

For any one slot, upper bounds on its degree are
$$
 (M-1)+8(M-1)+4(2M-1)+3+18(M-k)+6k\le36M .
$$
The last two terms charge, respectively, the frame endpoints and the outside slots. A witness has degree at most $M-k$ in each of its frame endpoints and at most one in each outside variable. The cross product is separately linear. All factors are invariant with fixed target-dependent coefficients, including the witness dot products. The bandwidth rule therefore proves the claimed uniform bound.

The argument controls the degree **per input vector**. The total degree can be quadratic, consistent with lower bounds for total polynomial degree. Neither a generic configuration hypothesis nor a pair-specific positive lower bound on distances is needed. The constant and number of channels are not optimized.
