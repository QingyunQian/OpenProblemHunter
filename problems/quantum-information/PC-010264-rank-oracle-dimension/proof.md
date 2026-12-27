# PC-10264 · A sharp dimension barrier for coherent rank tests of the trace

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The proposed Fourier route to the matrix product uses a scalar oracle for $\operatorname{tr}(ABC)$. This result tests the possibility of supplying that oracle by low-dimensional rank gadgets. It is a restriction on the reduction, leaving general quantum random access open.

**Model.** Two unknown integer matrices $A,B$ have dimension $n$. An address $j$ specifies a matrix $M_j(A,B)$ of dimension at most $r$. A coherent query adds its exact rational rank to an answer register reversibly. The algorithm may superpose arbitrary addresses, use adaptive quantum computation and even have an unlimited address catalogue of finite size. Between queries its gates are independent of the unknown inputs. Initially it may also read up to $s$ entries by a deterministic adaptive classical procedure. Each addressed matrix has polynomial entries of degree at most $D\ge1$, computed jointly by affine operations and at most $b$ scalar multiplication gates between nonconstant quantities. Coefficients may depend on the address and the initial transcript. The model includes affine block constructions at $D=1,b=0$. Rank answers are the only subsequent access to the data.

**Theorem.** Let $m=n^2-s\ge2$. Suppose $r+b\le m$. For any integer $L\ge2$, distinguishing
$$
 \operatorname{tr}(AB)=1\quad\text{from}\quad\operatorname{tr}(AB)=2
$$
with success at least $2/3$ on every input of entry magnitudes at most $4n^2 L^3$ requires at least
$$
 T\ \ge\ \frac1{12}\sqrt{\frac{L}{3Dr}}
$$
rank queries. This applies also to writing the entire product, and to implementing a general trace routine by taking $C=I$. For example $s=0$, $D=1$, $r=O(n)$ and $L=n^5$ require $\Omega(n^2)$ queries on $O(\log n)$-bit data. At $s=0$ one affine test of size $n^2+1$ suffices for the two trace values. Thus the transition is sharp for the affine decision gadget. Its size, construction cost and decision-only output prevent this positive endpoint from solving the original problem.

## A geometric obstruction for every address

Answer zero in the initial transcript. Among the $n^2$ paired coordinates $(A_{ij},B_{ji})$ choose $m$ untouched pairs, set all other entries to zero and call the two free vectors $x,y$. Then the trace is $x\cdot y$. Fix $t=1$ or $2$ and work over $\mathbb C$ on the hypersurface $F=x\cdot y-t=0$.

Every affine subspace in this hypersurface has dimension at most $m-1$. Indeed the direction space is totally isotropic for the polar bilinear form of the quadratic $x\cdot y$ and is orthogonal to a base point of nonzero quadratic value. The latter's orthogonal complement is nondegenerate of dimension $2m-1$. A totally isotropic subspace lies in its own orthogonal complement there.

Take any nonzero determinant polynomial $P$ of a square minor of size $k\le r$. It cannot have $F$ as a factor. Otherwise write $P=F^a H$, $a>0$, $F\nmid H$. The polynomial $F$ is irreducible by viewing it as primitive linear in $y_m$ over the polynomial ring in the other coordinates. Choose a point $z$ on $F=0$ with $H(z)\ne0$ (substitution for $y_m$ on $x_m\ne0$ suffices). Fix a nonzero null vector of the minor there.

Construct an affine subspace through $z$ by processing each multiplication gate in order. As its two inputs are affine on the current subspace, freezing the first at its value at $z$ costs at most one dimension and makes the output affine. At the end impose the $k$ affine equations preserving the chosen null vector. The resulting subspace has dimension at least $2m-b-k\ge m$. On it $P$ vanishes identically while $H$ is nonzero at $z$. Polynomial functions on an affine space form an integral domain, so $F$ vanishes identically there. This contradicts the dimension bound. In particular the argument covers arbitrary multiplicity of the proposed factor.

## Small integer instances and quantum queries

A grid on a single slice such as $x_m=1$ could destroy a nonzero minor. Instead choose three independent vectors $u,v,a$ of length $m-1$, each coordinate uniform in $\{1,\dots,L\}$, and set
$$
 x=(u,1+a\cdot u),\quad w=t-u\cdot v,\qquad y=(v-aw,w).
$$
Then $x\cdot y=t$ and all entries are within the stated bound. Over $\mathbb C$ this map reaches every point of the quadric with $u\ne0$. Indeed choose $a$ with $a\cdot u=x_m-1$ and set $v=y_{<m}+a y_m$. Consequently every nonzero minor above remains a nonzero polynomial of degree at most $3Dr$ after substitution. For each address choose one minor witnessing its generic rank (the largest nonzero symbolic minor). The probability that the actual rank differs from this generic value is at most $\eta=3Dr/L$, for either $t$. This polynomial zero bound follows by induction on variables, charging the degree in the last variable for roots and the remaining degree for failure of its leading coefficient. An identically zero matrix has no exceptional inputs.

Compare to the input-independent oracle returning the generic rank for each address. Immediately before any query in that reference computation the expected squared amplitude on exceptional addresses is at most $\eta$, by averaging the individual bounds with the fixed query probabilities. Two answer unitaries differ by norm at most two there and agree elsewhere. Telescoping the products with reference prefixes and actual suffixes and applying Cauchy–Schwarz bounds the mean final state-vector distance by $2T\sqrt\eta$. Measurements may be purified. Since event probabilities differ by at most this pure-state distance, the two ensemble acceptance probabilities differ by at most $4T\sqrt\eta$. Success forces a difference at least $1/3$, giving the theorem.

Finally the block matrix with rows $(I,x)$ and $(y^t,1)$, now with $n^2$ paired entries and column vectors $x,y$, has determinant $1-y^t x$. Its rank distinguishes both promised cases. The obstruction concerns small rank-only gadgets, even with free coherent choice among them. A QRAM algorithm can read the inputs and compute $\operatorname{tr}(AB)$ directly in quadratic time. The theorem cannot separate such algorithms or exclude more general implementations of the Fourier phase.
