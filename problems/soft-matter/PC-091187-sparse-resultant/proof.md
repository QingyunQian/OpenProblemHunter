# A smaller universal exponent for noncontact gaps in isostatic sphere clusters

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Write $G(d)=(d+1)^{-1}\sum_{j=0}^d\log_2(j!)$. I obtain the strict improvement
$$
\boxed{\Gamma\le 1+G(6)-2G(3)<2.72.}
$$
This is an upper bound. The construction in the question giving $1/4$ remains the lower bound. A count of embeddings by itself would give no separation estimate for distances. The essential point here is to bound **all coefficient-block degrees** of a sparse resultant, including the ones that do not count the embeddings of the original system.

## 1. Counting orientations with a few exceptions

Let a simple graph on $k$ vertices have at most $3k$ edges. Prescribe an indegree $r_i=3$ except at a bounded number of vertices where an integer $0\le r_i\le4$ is specified. The number of orientations meeting these constraints is at most
$$
k^{O(1)} 2^{k H},\qquad H=G(6)-2G(3).
$$
Assume the set is nonempty, choose a uniform orientation and independently a uniform random ordering of the vertices. In this order reveal the directions of all edges from the current vertex to later vertices. If $j$ edges remain and $h$ of these must enter the vertex, the conditional entropy of this reveal is at most $\log_2\binom jh$, since the previous reveals determine $h$. By the chain rule, averaging these costs bounds the log count. Holding the orientation fixed, at a vertex of degree $d$ the number $j$ is uniform on $0,\ldots,d$. Similarly $h$ is uniform on $0,\ldots,r_i$ and $j-h$ is uniform on $0,\ldots,d-r_i$, by relative ranks in the respective subsets. Independence between the three is unnecessary. The expected cost bound is therefore
$$
G(d)-G(r_i)-G(d-r_i).
$$
At an exceptional vertex the cost is at most $4\log_2(k+1)$. At an ordinary vertex, $d\ge3$ and
$$
G(d)-G(3)-G(d-3)\le H+\tfrac38(d-6).
$$
To see this, put $a_n=G(n)-G(n-1)=\sum_{i=1}^n i\log_2 i/[n(n+1)]$ and $b_n=a_{n+1}-a_n$. Direct subtraction gives
$$
b_1=\tfrac13,\quad b_{n+1}=\frac{n b_n+\log_2((n+2)/(n+1))}{n+3}.
$$
Thus $b_n$ decreases by induction, since each step averages its previous value with a decreasing sequence $\log_2((n+2)/(n+1))/3$ starting below it. Hence $G(d)-G(d-3)$ is discretely concave. Its left and right differences at six straddle $3/8$, specifically $a_6-a_3>3/8>a_7-a_4$. These and $H<43/25$ are elementary comparisons of integer powers after clearing denominators, reproduced in the verifier. Summing the affine bound costs only $O(1)$ extra since $\sum d_i\le6k$ and there are boundedly many exceptions.

## 2. A square lifted system

For an admissible cluster with $k$ spheres choose three noncollinear centers. Such centers exist since collinear bars cannot have the required rank. In a suitable rigid frame impose six scalar linear equations setting $p_1=0$, $p_{2y}=p_{2z}=0$, $p_{3z}=0$ with $p_{2x}p_{3y}\ne0$. Introduce a fourth coordinate $w_i$ at each vertex. Besides the gauges use
$$
w_i-p_i\cdot p_i=0,\qquad
w_i+w_j-2p_i\cdot p_j-1=0\quad(ij\text{ a contact}).
$$
There are $n=4k$ equations in $n$ variables. The Jacobian is invertible at the selected embedding. Eliminating $dw_i$ leaves the rigidity matrix times two and the six gauges that kill precisely the infinitesimal rigid motions. Translate each coordinate by an integer from $\{1,2\}$ chosen to make it nonzero there. All coefficients remain bounded by an absolute constant.

For the specified noncontact $ab$ add an output equation
$$
w_a+w_b-2p_a\cdot p_b-1-t=0
$$
in the original coordinates, subject to the same translation. Thus the desired parameter is $t_0=|p_a-p_b|^2-1>0$.

Use the following support polytopes with **all their lattice points** as allowable monomials. Write $\Delta_i$ for the coordinate simplex including zero in block $i$ of dimension four and $\Delta$ for the full coordinate simplex.

* A vertex equation uses $2\Delta_i$.
* An edge equation uses $\Delta_i+\Delta_j$.
* A gauge on vertex $i$ uses $\Delta_i$.
* The output uses $2\Delta$.

The supports form an essential family of full lattice index one. The output contains zero and all unit vectors. Any subset of the original equations has joint support dimension at least its cardinality because their rows in the Jacobian are independent and each support contains zero. Any proper subset including the output has full dimension. These are precisely the dimension requirements for essentiality.

## 3. Controlling the height

By the degree formula and Theorem 1.1 of [Sombra](https://arxiv.org/pdf/math/0211449), the primitive sparse resultant $R$ has degree $D_i$ in equation block $i$ equal to the normalized mixed volume omitting that block, and
$$
\log_2\|R\|_\infty\le\sum_i D_i\log_2|\mathcal A_i|,
$$
where $\mathcal A_i$ is its support and the norm is maximum absolute polynomial coefficient.

In any omitted-block computation enlarge the output, if present, to $2\sum\Delta_i$. Expand by mixed-volume multilinearity and monotonicity. A selection of block simplices contributes zero unless every vertex is selected four times, in which case it contributes one before scalar factors. This follows by taking the fully mixed coefficient of the volume polynomial of a product of four-dimensional simplices. Each retained vertex equation costs a scalar two. The output costs at most $2k$ choices counting its scalar. The gauges are fixed, and each retained edge chooses one endpoint. Orient the edge into this endpoint. The required indegree is three except for vertices supporting gauges, an omitted vertex equation or the selected output term. It lies between zero and four whenever the selection is feasible. The retained edge graph is simple with at most $3k$ edges. Section 1 now gives, uniformly in the omission,
$$
D_i\le k^{O(1)}2^{(1+H)k}.
$$
Since the support sizes are polynomial in $k$, the same bound holds for $\log_2\|R\|_1$. Indeed the number of monomials is at most $\prod_i|\mathcal A_i|^{D_i}$.

## 4. Specializing without a genericity assumption

A direct specialization of $R$ could vanish identically in $t$. Add $\varepsilon u_{i,\alpha}$ to every allowable coefficient, including the output coefficients, with independent indeterminates $u$. The resulting polynomial in $t,\varepsilon,u$ is nonzero by setting $\varepsilon=1$ and varying $u$. Its coefficient one-norm has logarithm at most $k^{O(1)}2^{(1+H)k}$ by the preceding estimate and bounded input coefficient norms.

Let $P(t,u)$ be the first nonzero coefficient in $\varepsilon$. For each fixed complex $u$, at $\varepsilon=0$ the selected common solution has nonzero coordinates, and the augmented Jacobian in coordinates and $t$ is invertible by the output derivative $-1$. The implicit function theorem gives nearby torus solutions with $t(\varepsilon)\to t_0$. The resultant vanishes there, so division by the first power and passage to the limit gives $P(t_0,u)=0$ for all $u$. Some nonzero integer coefficient polynomial in $t$ obtained by extracting a monomial in $u$ therefore annihilates $t_0$ and satisfies the same norm bound.

Remove any powers of $t$ from it. If $0<t_0<1$, the nonzero integer constant term forces $1\le t_0\|P\|_1$. Consequently any gap $g<1/2$ satisfies
$$
g=\frac{t_0}{2+g}\ \ge\ \frac13\,2^{-k^{O(1)}2^{(1+H)k}} .
$$
This also holds for $t_0\ge1$ in the given gap range. The constants are uniform, so taking the budget infimum and the two logarithms proves the bound.
