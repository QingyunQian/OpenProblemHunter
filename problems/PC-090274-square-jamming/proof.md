# The sharp individual jamming exponent on the sparse side of the square torus

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

Use the model of [PC-90274](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661), with even $L$, $N=L^2$. Write $p_I$ for the probability that the random sequential process produces the specified maximal independent set $I$, and $r=|I|/N$. All logs are natural. Let
$$
 K(x,y)=\max(x,y)^2,\quad \lambda=\|K\|_{L^2[0,1]\to L^2[0,1]},
 \quad A=\tfrac14\log 5,\quad B=-\tfrac12\log\lambda,
 \quad H(r)=(2-6r)A+(5r-1)B .
$$

**Theorem.** Uniformly in $I$,
$$
 p_I\le\exp\left(-NH(r)+\tfrac{N}{2}11^{-L/4}\right)
 \qquad (L\ge 12).
 \tag{1}
$$
For every $r_0\in[1/5,1/3]$ there are maximal independent sets with $r\to r_0$ and $-N^{-1}\log p_I\to H(r_0)$. Consequently the affine rate on this whole interval is sharp in the individual-configuration problem.

**Consequence for the question.** With the static bound in [Zhang and Cui #2752](https://github.com/OpenRSI-Foundation/physics-commons/issues/2752), the requested exponential lower-tail comparison holds through $j/N=0.2973$, improving $0.297$. The portion $(0.2973,0.3311)$ is unresolved here. In particular (1) does not give the full statement. The proof of (1) and its sharpness is independent of any finite computer certificate.

## 1. The two probability densities

We use the parity split of [#2752, §§5–6](https://github.com/DelicateNorman/pc-90274/blob/52df7a4e32ff12867322119d0304c92d53f0349e/submission/proof.md). Give each $i\in I$ an independent uniform variable $x_i$ on $[0,1]$, representing one minus arrival time. For a site $v$ outside $I$, let $k_v$ be the number of its neighbors in $I$, and let $f_v$ be the maximum of their variables. The required event says that each outside arrival is later than some neighboring arrival in $I$. This is necessary and sufficient by induction through the arrival order. Integrating the outside variables gives
$$
 p_I=\int \prod_{v\notin I} f_v .
$$
Split the outside sites by parity of their first coordinate. For $a=0,1$ put
$$
 G_a=\prod_{v\text{ in class }a} f_v^2,\quad
 J_a=\int G_a,\quad q_a=G_a/J_a,\quad
 p_I=\sqrt{J_0J_1}\,\mathcal A,\qquad
 \mathcal A=\int\sqrt{q_0q_1}.
 \tag{2}
$$
We will need a strict upper bound on the affinity $\mathcal A$ in the presence of certain cycles.

In each class make a graph on its outside sites. Each variable occurs at precisely two opposite neighbors of its site, hence becomes the edge joining those neighbors. The graph is simple and consists of axial steps of length two. Its vertices have degrees $k_v\in\{1,2,3,4\}$. The two graphs use the same variables with different incidences. In either graph the shortest possible cycle has length four. A cycle of length less than $L/2$ lifts to a simple closed square-grid polygon in the plane after dividing lengths by two.

## 2. Cost of paths and cycles

For the self-adjoint compact operator $K$, write its eigenvalues in decreasing order of modulus as $\lambda_1,\lambda_2,\ldots$. Its norm is a positive eigenvalue by the Rayleigh principle and taking the absolute value of a test function. Take $\lambda_1=\lambda$. The Rayleigh quotient of $1+(7/5)x^3$ is $61/110$. Also $\sum_i\lambda_i^2=\iint \max(x,y)^4=1/3$. Hence
$$
 \sum_{i>1}(\lambda_i/\lambda)^2
 \le (1/3)(110/61)^2-1 < 1/11.
$$
Thus for $m\ge2$,
$$
 \operatorname{tr}K^m\le\lambda^m(1+11^{-m/2}).
 \tag{3}
$$

For any product of square-integrable vertex functions on independent edge variables of a loopless graph, the integral of its absolute value is at most the product of their $L^2$ norms. Apply Cauchy–Schwarz in one edge variable at a time to its two distinct endpoints, replacing the two functions by the corresponding partial norms. Parallel edges are allowed. The squared maximum at a degree-$k$ vertex has norm $\sqrt{k/(k+4)}$.

As in #2752, contract degree-two paths first. A pure degree-two cycle of length $m$ contributes $\operatorname{tr}K^m$, by composing the kernels. A chain with $s$ internal degree-two sites and different endpoints can be absorbed into one endpoint at norm cost at most $\lambda^s$, by applying $K^s$ in that argument. A chain returning to its initial endpoint has $s\ge3$. Leave its composite kernel as a single extra vertex with two edges to that endpoint. Its cost is at most
$$
 \|K^s\|_{\rm HS}\le\lambda^s(1+11^{-s})^{1/2}
$$
by (3). Apply the loopless graph norm bound to what remains. Multiple chains incident to the same vertex act on separate arguments.

After the square root in (2), the base costs in $-\log p_I$ are $h_k=\tfrac14\log(1+4/k)$ for $k\ne2$ and $B$ for $k=2$. These costs are subject to three corrections.

* Each return incurs loss at most $11^{-3}/4$. It uses two incidences at a vertex of degree at least three.
* A pure cycle of length $m$ incurs loss at most $11^{-m/2}/2$. Those with $m\ge L/2$ together lose at most $N11^{-L/4}/2$.
* For a shorter pure cycle call it **charged** if one of its variables occurs in a factor of degree at least three in the opposite class. Assign the cycle to one such factor. Each degree-$k$ factor receives at most $k$ assignments, since each variable lies on at most one pure cycle in that other graph. Each assigned loss is at most $11^{-2}/2$.

The costs at $k=3,4$ pay for both returns and charged cycles. Indeed
$$
 h_k-\lfloor k/2\rfloor/(4\cdot11^3)-k/(2\cdot11^2)
 \ \ge\ (2-k)A+(k-1)B .
 \tag{4}
$$
For example $h_3>0.211,\ h_4>0.17,\ A>0.402,\ B<0.296$ using $\lambda\ge61/110$. The logarithmic inequalities here and below can be verified by the series
$\log u=2\sum_{j\ge0}w^{2j+1}/(2j+1)$ with $w=(u-1)/(u+1)$ for $u>1$. Keeping the first 24 terms leaves at most $2w^{49}/(49(1-w^2))$ for each such evaluation.

It remains to cover the loss of the **uncharged short cycles**, with no spare cost required from any vertex.

## 3. A strict two-variable affinity bound

Let $x,y$ be independent uniform coordinates before weighting. For $a,b\in[0,1]$ consider the kernel
$$
 M(x,y)=g_a(x)g_b(y)\max(x,y),\quad g_a(x)=\max(x,a).
$$
The affinity between the density $M^2/\|M\|_{\rm HS}^2$ and any product probability density is at most $1-1/4500$.

To prove this, put $T=\|M\|_{\rm HS}^2$. If $\sigma_i$ are its singular values, in decreasing order, the affinity is at most $\sigma_1/\sqrt T$ since the square root of a product density is a unit product vector. Define
$$
 D=\int_{x_1<x_2,\ y_1<y_2}\det(M(x_i,y_j))_{i,j=1,2}^2
             \,dx_1dx_2dy_1dy_2 .
$$
Expanding on the full cube and dividing by four gives
$D=(T^2-\sum_i\sigma_i^4)/2=\sum_{i<j}\sigma_i^2\sigma_j^2\le T(T-\sigma_1^2)$.
The affinity is therefore at most $1-D/(2T^2)$.

Always $D\ge D_0$ for the choice $a=b=0$, since the row and column multipliers only increase. In sorted coordinates $u<v<w<z$, four of the six interleavings have determinant magnitude $z(w-v)$ before these multipliers, and the two separated orderings give zero. Thus
$$
 D_0=4\int_{0<u<v<w<z<1}u^2v^2w^2z^4(w-v)^2\,du\,dv\,dw\,dz
     =1/22176 .
$$
If $a,b\le7/10$, then
$$
 T\le\left((1+2(7/10)^3)/3\right)^2,\qquad T^2<1/10 .
$$
Otherwise suppose $a>7/10$ by symmetry. In two of the four contributing orders the smallest coordinate is $x_1=u$. In these replace the lower bound $u^2$ by $(7/10)^2$. The ratio of the integral with $u^2$ removed to the original is at least $42/5$. Indeed integrating out $u$ changes $v^3/3$ to $v$. Integrating $v$ then changes $w^8/504$ to $w^6/60$, a ratio $(42/5)w^{-2}$. Hence
$$
 D\ge D_0\big(1+(7/10)^2(42/5)\big)/2>(5/2)D_0 .
$$
In this case use $T\le\iint\max(x,y)^2=1/2$. Both cases give $D/(2T^2)\ge 5/22176>1/4500$.

## 4. Paying for the remaining cycles

Every uncharged short cycle has at least four straight vertices. Indeed two consecutive like turns on the lifted polygon would give three sides of a unit square. The three edge midpoints are occupied neighbors of the square center in the original coordinates. This center is outside $I$ and has degree at least three in the opposite class, contradicting absence of a charge. Between straight vertices, turns therefore alternate, and each run contributes at most one in absolute signed quarter-turns. A closed simple polygon has total signed turning of magnitude four in these units. The cyclic case without any straight vertex has alternating turns and total zero, so it too is excluded. Since at least four turns are necessary, the length is at least eight.

Let there be $C$ such cycles in the two graphs. Take the class with at least $C/2$ cycles and mark exactly four of the straight vertices per cycle. Each mark designates the two variables of the incident edges. Select marks greedily, each time removing all four marks on that cycle and all marks on other cycles whose variables share an opposite-class factor with either chosen variable. Each of the two variables occurs in two opposite-class factors of degree at most two. Each other variable encountered belongs to at most two marks in our chosen class. Thus each selection removes at most $4+2\cdot2\cdot2=12$ marks and we select at least $C/6$ pairs.

Condition both densities in (2) on all variables outside the selected pairs. The conditional laws factor across pairs under each density. In the chosen class the cycles are disjoint, with only one selected pair per cycle. In the opposite class this follows from the removals. For one pair in the chosen class, its shared vertex gives the squared maximum and its two other endpoints each give a squared maximum against a fixed value. This is exactly $M^2$ after normalization. In the other class the two variables cannot occur in one factor, since the two occupied sites are opposite neighbors of the straight vertex and have only that common neighbor. Their conditional density is a product.

The conditional affinities multiply. Integrating against the geometric mean of the two marginal densities of the conditioning variables, whose integral is at most one, yields
$$
 \mathcal A\le(1-1/4500)^{C/6}\le\exp(-C/27000).
$$
This covers the remaining loss $C/(2\cdot11^4)$ by (3). After (4) every outside vertex now pays at least the affine cost $(2-k_v)A+(k_v-1)B$, apart from the long-cycle error. There are $(1-r)N$ outside vertices and their degrees sum to $4rN$. This proves (1).

## 5. Sharpness

At density $1/5$ take the pattern $x+2y=0\bmod 5$ in integer lattice coordinates. Each outside site has exactly one occupied neighbor, and each variable contributes $\int_0^1 u^4\,du=1/5$. The resulting cost per site is $(\log5)/5=H(1/5)$.

At density $1/3$ take $x+y=0\bmod 3$. Each occupied diagonal is a cycle of $L$ variables. Each consecutive pair controls two outside maxima, one on either side. Thus on tori of compatible sizes each diagonal contributes $\operatorname{tr}K^L$, which is at least $\lambda^L$ for even $L$ and at most $\lambda^L(1+11^{-L/2})$. The limiting cost per site is $-\log\lambda/3=H(1/3)$.

For mixtures, first work on even tori of side divisible by 15. Cut the two patterns into disjoint vertical bands of the desired area fractions with two empty separating columns at each interface, and extend their union greedily to a maximal independent set. Only $O(L)$ sites can change outside the exact interiors. For arbitrary even $L$ the same construction uses patterns cut from a compatible torus of side $L'$ equal to the next multiple of 30, leaving two rows of clearance across the horizontal seam as well.

Here are details controlling probabilities under cutting. All factors are increasing functions of the occupied variables, so the integral of their product is at least the product of the integrals of any disjoint groups of factors, by positive association of independent coordinates. This inequality follows from the one-variable covariance inequality for increasing functions and induction on coordinates. Each of the $O(L)$ seam factors has expectation at least $1/2$. Group interior factors according to the pattern they came from. The two interiors can be treated separately.

In the density-$1/5$ interior, taking all four incident factors of each touched variable only decreases the product, and the number of touched variables is the band area divided by five plus $O(L)$. In the stripe interior, complete every touched pair to its two factors. The retained edges on each reference diagonal form a bounded number of paths or a whole cycle, since the vertical band and any row cut each impose a cyclic interval on the diagonal. One may simply include all edges in the band extended by two columns on both sides, on the full reference height, adding only $O(L)$ edges. Independent dummy variables can be introduced for missing endpoints. There are at most $O(L)$ paths and the total edge count is the band area divided by three plus $O(L)$. A path of $m$ edges contributes $\langle1,K^m1\rangle\ge c_0\lambda^m$ for an absolute $c_0>0$. Indeed take a nonnegative unit eigenfunction $h$ for $\lambda$, which is bounded since $K$ has bounded kernel. Positivity of the kernel allows replacing both copies of $1$ by $h/\|h\|_\infty$. This proves the lower bound on $p_I$ with the linearly interpolated cost plus $O(L)$ in the exponent. Together with (1) and affinity of $H$ it proves sharpness.

## 6. Consequence for lower tails and limitation of the comparison

Write $Z_L$ for the number of maximal independent sets. We use two existing estimates of [Zhang and Cui, §§2, 5–6 of #2752](https://github.com/DelicateNorman/pc-90274/blob/52df7a4e32ff12867322119d0304c92d53f0349e/submission/proof.md):
$$
 \limsup N^{-1}\log Z_L\le s_+=\log(317/20)/12,\qquad
 H_0(0.297)>s_+ .
$$
Here $H_0$ is the same affine formula with $B_0=\tfrac18\log(21/2)$ in place of $B$. The first estimate uses their integer transfer calculation. The second is their explicit scalar comparison. We use their published estimates as inputs, without claiming an independent replay of their computation.

We have $\operatorname{tr}K^4=2/21$ as in #2752. This follows by squaring the kernel of $K^2$, equal to $x^3 y^2+y^2(y^3-x^3)/3+(1-y^5)/5$ for $x\le y$, and integrating over both halves. Moreover $K$ has an eigenvalue below $-3/20$. On the span of $1,x^3$, the form of $K+(3/20)I$ has negative determinant, since its matrix is
$$
 \begin{pmatrix}1/2&5/28\\5/28&1/20\end{pmatrix}
 +\tfrac3{20}\begin{pmatrix}1&1/4\\1/4&1/7\end{pmatrix}.
$$
Thus $\lambda^4\le 2/21-(3/20)^4$. Taking logarithms gives
$$
 B-B_0\ge (21/2)(3/20)^4/8 .
$$
Here $-\log(1-u)\ge u$ suffices. Using $A<0.403$ and $B\ge B_0>0.29$, we obtain
$$
 H(0.2973)-H_0(0.297)
 =0.485(B-B_0)-0.0003(6A-5B)>0.
$$
The slope of $H$ is negative. Thus (1) gives $p_I Z_L\le e^{-cN}$ uniformly for all $r\le0.2973$ and some $c>0$ for large even $L$. Summing this termwise over $|I|\le j$ proves
$$
 \Pr(X\le j)\le e^{-cN}\Pr(Y\le j)\qquad(j/N\le0.2973),
$$
including empty events.

There is a precise obstruction to pushing this method further. Put $s=\limsup_{L\to\infty,\ L\ {\rm even}} N^{-1}\log Z_L$. At any cutoff $r_0\in(1/5,1/3]$ a uniform exponential comparison of **each** $p_I$ to $1/Z_L$ for all $r\le r_0$ holds exactly when $H(r_0)>s$. Sufficiency is (1). For necessity take the sharpness construction on a subsequence achieving $s$, first at a density strictly below $r_0$ and then approach $r_0$. The exponential margin would imply $H(r_0)\ge s+c$. In particular #2752 gives $s\ge(\log24)/15>H(0.32)$. Any resolution up to one third must therefore allow some individual configurations to violate the desired comparison.

## 7. An aggregate sufficient condition for the remaining interval

Here is a possible route past the obstruction. It reduces the unresolved band to a **single** exponential moment estimate. Let $b=0.3311$ and $a=1/5$. From [#2752, §4](https://github.com/DelicateNorman/pc-90274/blob/52df7a4e32ff12867322119d0304c92d53f0349e/submission/proof.md), a uniformly random maximal independent set has density at most $b$ with probability tending to one. Then, uniformly for $0.2973\le r=j/N\le b$,
$$
 N^{-1}\log\Pr(Y\le j)\ge -s\,\frac{b-r}{b-a}-o(1).
 \tag{5}
$$
Indeed fix a small $\eta>0$ and choose an arbitrarily large even block side $l$ along the limsup for $s$. There are at least $\exp((s-\eta)l^2)$ torus blocks of density at most $b$. In a fraction $(r-a)/(b-a)-\eta$ of the large torus area, use disjoint $l$-square blocks, rounding the number down. Use blocks cut from the density-$a$ code elsewhere. Leave an outer frame of width one vacant in each block before extending greedily. No two block interiors conflict. All sites at distance two or more from the frame are already occupied or dominated as originally, so only $O(l)$ sites per block can change. One output can arise from at most $\exp(O(l))$ choices per block by the same observation. The untiled fringe costs $O(lL)$ sites. First fix $l$ sufficiently large relative to $\eta$ and then take $L$ large. The density slack $\eta(b-a)$ absorbs these changes, and the loss in log count per site is $O(\eta)+O(1/l)+O(l/L)$ uniformly in $r$. Divide by $Z_L$ and let $\eta\downarrow0$ to get (5).

In particular it would suffice to show
$$
 \limsup_{L\to\infty,\ L\ {\rm even}}
 N^{-1}\log \mathbb E \exp[-1.76(X-bN)]<0 .                  \tag{6}
$$
Indeed $1.76(b-a)>s_+\ge s$, so Markov's inequality and (5) give uniform exponential separation throughout the band. Condition (6) is an unproved target. The proof of (1) does not rely on it.
