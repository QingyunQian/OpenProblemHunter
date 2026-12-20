# A graded amplitude formula for the Weyl–Bell roof

All costs are in bits. This is a constructive evaluation for every input of [PC-90485](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90485). Sections 1–5 give a finite linear program at any resolution, an explicit lower witness with a uniform error estimate, and a formula for an exact attaining ensemble. Section 6 gives closed evaluations without taking the grid limit. The size of the general evaluation is exponential in the number of occupied labels.

## 1. Notation and the answer

Discard the zero entries of $p$ and keep its $k$ remaining labels in a fixed order. Write $W_i=X^{a_i}Z^{b_i}$, and for $z\in\mathbb C^k$ set

$$
M(z)=d^{-1/2}\sum_i z_i W_i,\quad s=\|z\|^2,\quad
q_i(z)=|z_i|^2/s,\quad
C(z)=s S(M(z)M(z)^*/s).
$$

Use $C(0)=0$. Orthogonality of the Weyls gives $\|M(z)\|_F^2=s$. Twirling a normalized seed by $\bar W\otimes W$ over all $d^2$ Weyls keeps $q$ and removes every off-diagonal Bell entry by orthogonality of the distinct conjugation characters, also for composite $d$. Conversely each vector of any positive-weight decomposition has support in the occupied span by positivity. Thus the problem is exactly to mix unit seeds at mean $q=p$ and minimize mean $C$. This is the symmetry reduction of [Vollbrecht and Werner](https://arxiv.org/abs/quant-ph/0010095). We still have to solve the resulting roof.

For $N=1,2,\ldots$, take the nonzero complex vectors $r$ whose real and imaginary coordinates lie in

$$
G_N=\{j|j|/N^2:-N\le j\le N,\ j\text{ integral}\}.
$$

Compute upper rational costs $u_r$ within $\eta=N^{-4}$ of $C(r)/\|r\|^2$. For definiteness one can use the first interval of width at most $\eta$ furnished by successive bisection of the algebraic eigenvalues and interval evaluation of the logarithms, taking its upper end. Zero eigenvalues are decidable for these grid matrices. Near zero one can also use monotonicity of $-x\log_2x$ on $[0,1/4]$. Set

$$
U_N=\min\bigg\{\sum_r w_r u_r:\ w_r\ge0,\quad \sum_r w_r q(r)=p\bigg\}.
$$

There are at most $(2N+1)^{2k}-1$ columns. Weights automatically sum to one. The coordinate rays guarantee feasibility. Take any optimal LP dual $y$, so $y\cdot q(r)\le u_r$ and $y\cdot p=U_N$. Put

$$
B=9\sqrt2/4,\qquad A_i=B\sqrt{p_i}/N^2,\qquad V=\sum_i A_i,
$$
$$
g(v)=(1+v)\log_2(1+v)-v\log_2 v+v\log_2 d,
$$
$$
D_N=g(V)+(1+V)\eta+\sum_i A_i(-y_i)_+ .
$$

**Answer.** With $L_N=\max(0,U_N-D_N)$,

$$
\boxed{\quad E_F=\sup_{m\ge0}L_{2^m}=\inf_{m\ge0}U_{2^m}
= U_1+\sum_{m\ge0}(U_{2^{m+1}}-U_{2^m}).\quad}
$$

The series converges absolutely. The gap is $O_{d,k}((1+\log N)/N^2)$ uniformly in the positive entries, even approaching a smaller face. An LP basis supplies at most $k$ seeds at every step. Section 5 specifies the limiting exact optimizer even at ties. For rational input every LP uses only rational data. For abstract reals the formulas use real arithmetic. A value evaluation with approximate input is discussed in Section 5.

## 2. From finitely many inequalities to all seeds

Round each real and imaginary part of an arbitrary unit $z$ independently to adjacent grid points with probabilities preserving its mean, giving $R$. For $x\ge0$ in an interval $[a,b]$ the variance is $(x-a)(b-x)$. In the first interval it is at most $x/N^2$. In subsequent intervals with lower index $j\ge1$ it is at most $(2j+1)^2/(4N^4)\le9x/(4N^2)$. Reflection handles negative coordinates. Consequently

$$
v_i=\mathbb E|R_i-z_i|^2\le B\sqrt{q_i(z)}/N^2,\qquad v=\sum_i v_i .
$$

Independent centered errors and $W_iW_i^*=I$ imply the particularly simple identity

$$
\mathbb E M(R)M(R)^*=M(z)M(z)^*+vI/d.
$$

The perspective $H(T)=\operatorname{tr}(T) S(T/\operatorname{tr}(T))$ is concave on positive matrices by entropy concavity with trace-adjusted weights. The entropy of a mixture is at most the mean entropy plus the Shannon entropy of its label (here the two matrices commute, so classical conditioning alone suffices). Thus

$$
\mathbb E C(R)\le H(M(z)M(z)^*+vI/d)\le C(z)+g(v).
$$

Multiply the finite dual inequalities by $\|R\|^2$ and average, counting the zero ray as zero. This gives the pointwise statement

$$
y\cdot q(z)\le C(z)+g(v)+(1+v)\eta+\sum_i(-y_i)_+v_i.
$$

For an explicit affine certificate replace $v_i$ on the right by $b_i(q)=B(q_i+p_i)/(2N^2\sqrt{p_i})$, which dominates it. Replace $g(v)$ by $g(V)+g'(V)(\sum_i b_i(q)-V)$ by concavity and monotonicity. Subtract these affine error terms from $y\cdot q$ to get a function $f_N(q)$ below **every** pure cost on the face. Its value at $p$ is $U_N-D_N$. The upper witness is the ensemble of LP rays, normalized and twirled. This proves the finite bracket, with no sampling assumption on the omitted rays.

## 3. Why tiny probabilities do not spoil the rate

Here are details bounding even a large negative LP price. On the unit ball, $C$ is Lipschitz with constant $K=6(\sqrt d+1)$. Indeed for singular values $t_j$ of $M$,
$C=\sum_j h(t_j)-h(\|z\|)$ with $h(t)=-t^2\log_2 t^2$. On $[0,1]$, $|h'|\le (4/e+2)/\ln2<6$. The Euclidean distance of the ordered singular-value lists is bounded by the Frobenius distance (expand the square and apply the trace singular-value inequality). This proves the estimate across rank changes.

In a primal optimum some positive-weight column has $q_i\ge p_i$. Its inequality is tight by complementary slackness. Write its normalized seed as $z$. Zero coordinate $i$ to obtain $z'$, still proportional to a grid ray unless zero. Subtracting the inequality for this projection from equality at $z$ gives

$$
y_i q_i\ge C(z)-C(z')-\eta\ge-K\sqrt{q_i}-\eta .
$$

For this column $q_i\ge 1/(2kN^4)$ by the spacing at zero and the norm bound. Therefore $(-y_i)_+\sqrt{p_i}\le K+\sqrt{2k}/N^2$. In particular a completely input-independent gap bound results by replacing $V$ by $B\sqrt k/N^2$ and the last sum in $D_N$ by $Bk(K+\sqrt{2k}/N^2)/N^2$. This proves the rate and the series claim. A uniform grid with a naive inverse-smallest-weight bound would lose this property.

## 4. Global witnesses including unoccupied labels

There is no need to assume existence of a finite supporting functional on the full simplex at a boundary optimum. See [Holevo and Shirokov](https://arxiv.org/abs/2608.27363) for the issue. Write $f_N(q)=\ell\cdot q$ on the occupied simplex by absorbing its constant term. For a unit vector in the entire Bell space, delete its outside coordinates of total probability $u$. Homogeneity gives a lower bound $\sum_{\rm in}\ell_i q_i$ for the cost of that projection, even if zero. The Lipschitz estimate with $K$ unchanged shows that the original cost is at least

$$
\sum_{\rm in}\ell_i q_i-\tau-\frac{K^2}{4\tau}\sum_{\rm out}q_i
$$

for every $\tau>0$, since $K\sqrt u\le\tau+K^2u/(4\tau)$. These are ordinary global Bell-diagonal operator witnesses on arbitrary pure states. Taking $\tau=N^{-2}$ achieves the same limiting lower bound at $p$.

## 5. A specified exact attaining ensemble

A matching value alone can leave the choice of optimizer ambiguous. The compact graph of the cost on unit seeds has compact convex hull. At the bottom over $p$ there is a support plane in its affine ambient space of dimension $k$ (using $\sum q_i=1$). Its contact face has dimension at most $k-1$, so at most $k$ seeds suffice by Carathéodory. If the hull already has dimension at most $k-1$, apply the theorem directly.

Pack the weighted seeds into columns $z_j$ of a $k\times k$ complex matrix $Z$, allowing zero columns. Its rows have norms $\sqrt{p_i}$, and conversely these row norms alone enforce the required mean. Write $F(Z)=\sum_j C(z_j)$. The following **finite-net limit formula** returns a single matrix without selecting any unspecified subsequence.

Order the $2k^2$ real coordinates row by row, alternating real and imaginary parts. In $T_m$ take each row independently from all nonzero Gaussian integer vectors with component parts bounded by $2^m$, rescaled to the required norm. Define in this order

$$
a_r=\lim_{m\to\infty}\ \min_{Z\in T_m}
\left[ Z_r +m\left(F(Z)-U_{2^m}+\sum_{l<r}|Z_l-a_l|\right)\right].
$$

These are nested limits of explicit finite lists. Even the constant $U_{2^m}$ can be replaced by the minimum of $F$ on that net. Rounding a unit row scaled by $2^m$ and renormalizing gives Frobenius covering radius at most $2\sqrt{2k}\,2^{-m}$ for large $m$, by summing row errors weighted by $p_i$. $F$ is $K\sqrt k$-Lipschitz. Hence a net point approximating the lexicographically least exact optimizer gives limsup at most its coordinate $r$ by induction, since $m2^{-m}\to0$. Conversely replacing $U_{2^m}$ by $E_F$ changes the formula by $o(1)$. The penalty is then nonnegative. Boundedness of the displayed minima forces any cluster point of their minimizers to have optimal cost and all prescribed earlier coordinates. Its coordinate $r$ is at least the lexicographic choice. This proves the limit and the induction.

Use the resulting matrix columns of nonzero norm, with weights $\|z_j\|^2/d^2$ for **each** of the $d^2$ local twirl images of each normalized column. This is a finite exact attaining ensemble. The coordinate selection is a mathematical limit formula with no claimed effective stopping rate at ties. For a certified near-optimal ensemble and value, Sections 1–3 have an explicit stopping rule independent of the selector. Also, changing $p$ to $p'$ on a common list (zeros allowed) and rescaling rows, filling any new rows arbitrarily, changes the optimum by at most $K\sqrt k\|\sqrt p-\sqrt{p'}\|_2$ by comparing in both directions. Thus one can approximate real input by rationals without deciding exact zero entries for the value.

## 6. Two analytic evaluations

### Noncommuting qutrit face

Use $I,X,Z$ in dimension three. Throughout the region in which the three numbers $p_i^{3/2}$ form a possibly degenerate triangle, the answer is

$$
\boxed{\ E_F=h_2\left(\frac{1+\sqrt{(1-2\sum_i p_i^2)/3}}{2}\right)\ },
$$

where $h_2$ is binary entropy. In particular at the uniform point this is $h_2(2/3)$ and at $(2/5,1/3,4/15)$ it is approximately $0.922735430807$.

For any seed on this face let $q$ be its probabilities. The six ordered nonzero differences of the labels are distinct, so the purity is $P=(1+\sum_{i\ne j}q_iq_j)/3=(2-\sum_i q_i^2)/3$ by Weyl orthogonality. Also $\det(z_1 I+z_2 X+z_3 Z)=z_1^3+z_2^3+z_3^3$, by expanding the two contributing permutations. The triangle condition permits phases making the determinant zero. Take the cube roots of the three oriented sides. This produces rank at most two, hence $P\ge1/2$ and the displayed binary spectrum, which the twirl attains.

To prove optimality against **all** decompositions, put $t=\|q-(1,1,1)/3\|_2$. For $P\ge1/2$ a spectrum with purity $P$ has entropy at least the binary expression above. Indeed its three entries have fixed first and second elementary symmetric functions. As their product increases, the derivative of entropy is minus the second divided difference of $\log_2$ on the entries, by differentiating the three roots of the monic cubic. This is positive by concavity. The feasible product interval starts at zero, since zero gives nonnegative real roots at this purity, and ends at the upper critical value of the cubic without its constant term. Intermediate horizontal levels retain three nonnegative roots, with endpoints handled by continuity. For $P<1/2$ use $S\ge-\log_2 P\ge 1+(1/2-P)/\ln 2$ by Jensen and the tangent at $1/2$ (we weakened its slope).

The combined lower function is convex in $q$. On $t^2\le1/6$ put $x=\sqrt{1/9-2t^2/3}$ and $A(x)=\operatorname{atanh}(x)/x$ with $A(0)=1$. Its radial derivative is $2tA(x)/(3\ln2)$. Its second derivative is the same positive prefactor $2/(3\ln2)$ times $A(x)-(2t^2/3)A'(x)/x>0$, because $A=\int_0^1(1-x^2u^2)^{-1}du\ge1$ and $A'/x\le2/[3(1-1/9)^2]$. Outside, the lower function is quadratic in $t$ and joins with continuous first derivative. It is therefore convex and nondecreasing in the radius. Jensen now proves the claim, including decompositions using seeds outside the triangle region.

### Every two-label edge, including composite dimensions

Let $r$ be the order of the difference of the two labels in $\mathbb Z_d^2$. The relative Weyl has the $r$th roots of unity as spectrum up to a common phase, each with multiplicity $d/r$. Its $r$th power is scalar and lower positive powers are traceless, so this follows by Fourier inversion. Let $y=2\sqrt{t(1-t)}$ for weights $t,1-t$, and $c_j=\cos(2\pi j/r)$. The least pure cost is

$$
e_r(t)=\log_2 d-\frac{1}{r\ln 2}\sum_{j=0}^{r-1}(1-yc_j)\ln(1-yc_j).
$$

Indeed an arbitrary phase translates the cosine arguments. In $(1-u)\ln(1-u)=-u+\sum_{n\ge2}u^n/[n(n-1)]$ the linear term averages to zero. Every power of the cosine has nonnegative Fourier coefficients, so after cyclic averaging each power is maximized by zero shift. Convergence at $y=1$ is absolute. The required phase places one spectral point at the destructive-interference direction.

**For every $r\ne3$ the roof equals $e_r(t)$ itself.** To check convexity put $D(y)=\langle(1-yc)\ln(1-yc)\rangle$ using the uniform average. Direct differentiation in $t$ gives the sign of $e_r''(t)$ as that of $D'(y)-y(1-y^2)D''(y)$ in the interior away from $t=1/2$. By the same nonnegative averaged powers, $D'(y)\ge y\langle c^2\rangle$. Since $\langle c^3\rangle=0$ for these orders,

$$
D''(y)=\langle c^2\rangle+y^2\langle c^4/(1-yc)\rangle,\qquad
(1-y^2)c^4/(1-yc)\le c^2(1+yc).
$$

Hence $(1-y^2)D''(y)\le\langle c^2\rangle$. At the center the first derivative tends to zero since $D'$ grows at most logarithmically. Continuity completes convexity. For $r=3$ the curve is exactly the qutrit benchmark from [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3616) plus $\log_2(d/3)$. Take the same lower convex envelope: equivalently the minimum chord value over $0\le a\le t\le b\le1$, allowing the single point $a=b=t$. This last equality follows by the two-seed argument on an edge. The chord weights are the respective barycentric weights. All these constructions use the same local twirl.
