# A restriction-rank and root-system obstruction for transversal CCZ

Qingyun Qian and Huai-Ming Yu

**Theorem.** Under [PC-90491](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90491), the number of logical triples satisfies $r\le65$, and

$$
\frac{n_1+n_2+n_3}{r}\ \ge\ \frac{237}{32}.
$$

Attainment requires $r=64$ and a full matching of three length-158 blocks. We do not prove attainability. Only the three Z-distance assumptions and the trilinear conditions are needed for the lower bound.

## 1. A contraction must reserve space for two stabilizer spaces

Write $C_a=S_a+\langle L_a\rangle$ for the allowed X words. Restrict coordinates to matched triples and label them by the same index in all three blocks. Remove any triple whose coordinate is identically zero on any one $C_a$. Its tensor contribution is zero. Write $m$ for the number left, so $3m\le n_1+n_2+n_3\le486$. We do not puncture the original codes when invoking distance.

In any block take columns of a basis of $S_a$, restricted to a set of the remaining positions. A zero stabilizer column would be zero on $C_a$, since otherwise the unit Z word there would be logical. Two equal stabilizer columns are equal on $C_a$ by the same argument using a Z word of weight two. These statements hold also with a basis of the restricted stabilizer image. Consequently if this image has dimension $t$, there are at most $2^t-1$ distinct full columns there.

Choose any representative $x$ of the sum of all $r$ logical X rows in block 1 and put $I=\operatorname{supp}(x)$ on the remaining matching. Contraction gives the identity pairing between the logical lists of blocks 2 and 3 restricted to $I$, with both stabilizer images in the corresponding radicals. If the two restricted stabilizer ranks are $t_2,t_3$, each full restricted space has dimension $r+t_a$ because pairing detects every logical coefficient. Thus for $a=2,3$,

$$
r+t_a\le 2^{t_a}-1.
$$

Moreover the stabilizer image of block 2 is orthogonal to the **whole** restricted space of block 3, so their dimensions sum to at most $|I|$. Put

$$
u=\min\{t\ge1:r+t\le 2^t-1\}, \qquad h=r+2u .
$$

We have $|I|\ge r+t_2+t_3\ge h$. This works cyclically for any of the three selectors. In particular $r\le m$.

## 2. Strict averaging and the first two slack values

Take a basis of the stabilizer image on the remaining matching in any one selector block. Its columns $p$ span $V=\mathbb F_2^s$ and are nonzero. Write $n_p$ for multiplicity. The chosen sum of logical rows has the same bit on identical columns by Section 1. Let its sign be $\epsilon_p$ (bit zero gives $+1$). Translating the selector by a stabilizer with coefficient vector $y$ gives the signed weight sum

$$
F(y)=\sum_{p\ne0} n_p\epsilon_p(-1)^{p\cdot y}
=m-2|I(y)|\le B,\qquad B=m-2h .
$$

Every term has mean zero. Distinct characters are orthogonal, so the mean square is $\sum n_p^2>0$. Thus $B\ge1$. In particular $r\le66$ by $m\le162$ and the definition of $u$.

Use a real matrix indexed by $V$ with diagonal $B$ and off-diagonal entry $-n_{p+q}\epsilon_{p+q}$ at $p,q$, interpreted as zero for absent columns. Its eigenvalues are $B-F(y)$ by the character basis. It is a Gram matrix. The graph of nonzero off-diagonal entries is connected because the columns span $V$.

* For $B=1$, unit vectors with nonzero inner product here are proportional by integrality. Connectedness makes all vectors proportional. Every nonzero column occurs exactly once and $m+1=2^s$.
* For $B=2$, vectors have squared norm two. Proportionality of their rays is a translation-invariant equivalence relation, so each class is a coset of a subgroup $K$ of size $k$, a power of two. Precisely the $k-1$ nonzero elements of $K$ have multiplicity two. All other multiplicities are zero or one. For any coset other than $K$, the absolute inner product with the vector indexed by zero is constant on that coset. Therefore the graph of distinct rays joined by nonorthogonality is regular, connected and vertex transitive, of degree
$$
d=\frac{m+2}{k}-2.
$$
In particular $k$ divides $m+2$. The number of rays is a power of two.

Still suppose $B=2$. Some selector has weight exactly $h$. Indeed the mean is $h+1$ and the weights are nonconstant integers. On this selector the two other restricted ranks have to equal $u$. Each of the other two blocks on the entire matching loses at most $k_{\max}-1$ distinct columns to repetitions, with $k_{\max}$ the largest power of two dividing $m+2$. This uses the preceding argument separately for each block. We get the necessary condition

$$
h-(k_{\max}-1)\le 2^u-1. \tag{1}
$$

## 3. A short list of possible degrees at slack two

First, if $d$ is odd, then $d+1$ is a power of two. Choose a vector-space complement of $K$ and restrict the Gram matrix to it. This selects one vector per ray, with entries still depending only on the difference of indices. Eigenvalues are 2 plus sums of $d$ signs, hence odd integers. Positive semidefiniteness forces each to be at least 1. Subtract the identity. The result is a positive semidefinite matrix with diagonal 1 and nonzero off-diagonal entries of absolute value 1. By connectedness its graph is complete, giving the assertion.

Second, for $d>56$ we claim that **either $d+2$ or $d/2+2$ is the sum of two integral powers of two**, with the second possibility allowed only for even $d$.

To see this, first exclude a Gram rank of at most 8. Fix a vector $v$ and orient one representative of each neighboring ray to have inner product 1 with $v$. Subtract $v/2$ from each. The resulting vectors have squared norm $3/2$ in dimension at most seven. Two different representatives originally had inner product $-1,0$ or $1$. The projected inner products are $-3/2,-1/2,1/2$. The first means antipodal, so each line occurs at most twice. The distinct lines are equiangular with absolute normalized inner product $1/3$. Their unit rank-one projectors have trace-inner-product Gram matrix with diagonal 1 and off-diagonal $1/9$, which is positive definite. The projectors are independent in the symmetric matrices of dimension at most $7\cdot8/2=28$. Thus at most 56 neighbors are possible.

For larger rank take the integer span of the Gram vectors. It is an integral lattice, discrete because inner products with a fixed spanning basis are integral. All vectors of squared norm two in it form a finite reduced crystallographic root system. Indeed reflection in such a vector $\alpha$ sends $x$ to $x-(x,\alpha)\alpha$, preserving the lattice and norm. The system spans, and is irreducible since the original generating rays are connected by nonorthogonality. By the [classification of simply laced root systems, MIT 18.755, Sections 21–23](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf), rank greater than eight leaves only A and D. In standard coordinates every ray is therefore supported on a pair of axes, with representatives of the form $e_i\pm e_j$ up to sign.

Make a simple graph on the used axes, with one edge for each distinct support. It is connected. A support occurs once or twice. Two distinct rays are neighbors exactly when their supports share precisely one axis. If any support occurs twice, the two rays have identical open neighborhoods and are nonadjacent. By vertex transitivity every ray then has such a partner. Disjoint supports could have at most eight common neighbors (four crossing pairs, each carrying at most two rays), so the partner must have identical support. Hence the multiplicity $c$ is constant, either 1 or 2.

The graph on axes now has a power of two edges. For any adjacent axes of degrees $a,b$ we have $d=c(a+b-2)$. Constant endpoint sum on a connected graph implies regularity or bipartition with constant degree on each side, by following paths. In the regular case the common degree divides twice the edge count. In the bipartite case each degree divides the edge count. Both degrees are thus powers of two. This proves the claim.

## 4. Finite arithmetic

For clarity, the entire last sieve before applying the slack-two tests is the following loop.

~~~python
for m in range(1, 163):
    for r in range(1, m+1):
        u = next(i for i in range(1, 10) if r+i < 2**i)
        B = m-2*(r+2*u)
        if B < 1 or (B == 1 and (m+1).bit_count() != 1):
            continue
        if r >= 66 or 96*m <= 237*r:
            print(r, m)
~~~

The ratio condition is exactly $3m/r\le237/32$. All five printed cases have $B=2$.

| $r$ | $m$ | Necessary test |
| ---: | ---: | --- |
| 56 | 138 | (1) would require $68-3\le63$ |
| 57 | 140 | (1) would require $69-1\le63$ |
| 64 | 158 | retained |
| 65 | 160 | degrees 160 and 79 |
| 66 | 162 | degrees 162, 80 and 39 |

For the last two rows the degrees list every possible power-of-two divisor $k$ of $m+2$. The odd degrees fail the $d+1$ test. At the even degrees the candidate sums are respectively $(162,82)$, $(164,83)$ and $(82,42)$. All have at least three set bits. This leaves only $(64,158)$ in the displayed range. The [verifier](verify.py) also scans the full parameter rectangle with rational arithmetic.

Since the total load is at least $3m$, the stated bound follows. Equality forces all blocks to have exactly $m=158$ positions, so no unmatched or discarded position can occur. The proof gives a restriction on possible optimizers. Existence at the endpoint remains open.
