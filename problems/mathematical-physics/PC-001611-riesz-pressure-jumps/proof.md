# PC-1611 · Semiconvexity in all dimensions and the exact one-dimensional singular set

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the question's $N\ge2$, $0<s<d$, $p=1+s/d$, and write $\Lambda$ for the optimal quotient. Let $\rho$ be **any** optimizing density, using its known continuous, compactly supported representative. Set
$$
V=|\cdot|^{-s}*\rho,\qquad f=p\Lambda\,\rho^{s/d}.
$$

**Results.** Both $f$ and $\rho$ are globally semiconvex and Lipschitz. In particular $\rho$ vanishes at least to order $d/s$ at the edge of its positivity set and is differentiable with zero derivative at every zero.

In dimension one, the positivity set is a single bounded interval $(a,b)$. Each outer endpoint has **exact** order $1/s$ with a finite positive leading coefficient. The density is continuously differentiable in the interior except precisely at the $N-1$ integer-mass quantiles, where its derivative has strictly positive jumps. We give the jump sizes below. In particular $C^1$ interior regularity fails for every optimizer in dimension one.

## 1. A lower second-difference estimate

Take a symmetric optimal plan $P$ and let $c(X)=\sum_{i<j}|x_i-x_j|^{-s}$. The functional
$$
\frac12\int \rho_P V_P-\int c\,dP-\Lambda\int\rho_P^p
$$
has maximum zero, with $\rho_P$ the summed marginal density. Also $\Lambda>0$ by testing an independent product of a smooth density. Differentiating along mixtures with any smooth compactly supported symmetric plan gives
$$
\sum_i (V-f)(x_i)-c(X)\ \le\ C, \tag{1}
$$
where $C$ is the $P$-average of the left side. Indeed the integral inequality localizes by symmetrizing bumps about any collision-free tuple. The convolution is continuous by boundedness and compact support. Equality holds $P$-almost surely and throughout its support by continuity and uniform separation. The latter follows directly because $V-f$ is bounded, and $c$ is bounded on the equality set.

At any $x$ with $\rho(x)>0$ there is a contact tuple in $\operatorname{supp}P$ containing $x$, by compactness and projection to the marginal. Varying this coordinate in (1) gives
$$
\delta_h^2(V-f)(x)\le C_1 |h|^2,\qquad
\delta_h^2 u(x)=u(x+h)+u(x-h)-2u(x)
$$
for all sufficiently small $|h|$, uniformly in $x$, by separation. Put $M_h=\sup_x(-\delta_h^2 f(x))_+$. Since $F(t)=(t/(p\Lambda))^{d/s}$ is increasing and convex with bounded derivative on the range of $f$, we have $\delta_h^2 \rho\ge -\|F'\|_\infty M_h$.

Split $|z|^{-s}=K_0+K_1$ with a smooth cutoff supported in a small ball, equal to one near zero, multiplying the kernel to give $K_0\ge0$. Take the ball small enough that $\|F'\|_\infty\|K_0\|_1\le1/2$. Then
$$
\delta_h^2 V \ge -M_h/2-N\|\nabla^2 K_1\|_\infty |h|^2.
$$
At positive points combine the two estimates, and at zeros use $\delta_h^2 f\ge0$. Taking the supremum yields $M_h\le C_2|h|^2$, hence semiconvexity of both functions, extending to all $h$ by boundedness. Adding a quadratic makes either function convex, so local Lipschitz continuity and compact support give global Lipschitz continuity. In particular
$$
\rho(x)\le C_3 \operatorname{dist}(x,\{\rho=0\})^{d/s},
$$
which proves the zero-set derivative assertion. Also $V\in C^1$ since its first derivative can be placed on the compactly supported Lipschitz density and translations of the locally integrable kernel are continuous in local $L^1$.

## 2. A pressure identity at every cut in dimension one

From now on $0<s<1$. Put $M(x)=\int_{-\infty}^x\rho$ and use its increasing quantile $Q$ on $(0,N)$. By Colombo, De Pascale and Di Marino's one-dimensional repulsive transport theorem the ordered positions under $P$ are distributed as
$$
X_j=Q(j+U),\qquad 0\le j<N,\qquad U\ \text{uniform on }(0,1).
$$
In particular they are separated by at least $1/\|\rho\|_\infty$.

At a spatial cut $z$ define
$$
A(z)=\int_{x<z<y}(y-x)^{-1-s}\rho(x)\rho(y)\,dx\,dy,\qquad
B(z)=\mathbb E\sum_{X_i<z<X_j}(X_j-X_i)^{-1-s}.
$$
Then
$$
\Lambda(p-1)\rho(z)^p=s[A(z)-B(z)]. \tag{2}
$$
For a bounded smooth velocity $v$ with compactly supported derivative, transport the whole optimal plan by $x\mapsto x+\epsilon v(x)$ in each coordinate. This is increasing for small $\epsilon$ of either sign. In the functional of Section 1 the derivative of the Hartree term is
$-s\int_{x<y}(v(y)-v(x))(y-x)^{-1-s}\rho(x)\rho(y)\,dx\,dy$.
The negative plan cost gives the opposite sign with the ordered sum. The local term contributes $\Lambda(p-1)\int v'\rho^p$ by the Jacobian formula. Differentiation is dominated by the original integrable costs times a constant by Lipschitz continuity of $v$. Insert $v(y)-v(x)=\int_x^y v'(z)\,dz$. Since $v'$ is arbitrary, stationarity gives (2) almost everywhere. Both sides are continuous. Indeed $B$ uses separated particles and atomless marginals, and the contribution in $A$ of $y-x<r$ is uniformly $O(r^{1-s})$. This proves (2) everywhere.

For $l,r>0$ let $L_l$ and $R_r$ count the particles in $(z-l,z)$ and $(z,z+r)$ respectively. Their means are the two masses $m_l,n_r$ of those intervals. For $\alpha=s+1$,
$$
A(z)-B(z)=\alpha(\alpha+1)\int_0^\infty\!\!\int_0^\infty
\frac{m_l n_r-\mathbb E[L_lR_r]}{(l+r)^{\alpha+2}}\,dl\,dr . \tag{3}
$$
This follows by integrating the kernel for $l>z-x$, $r>y-z$ separately in each nonnegative term. In mass coordinates the two adjoining intervals have lengths $m_l,n_r$ and common endpoint $M(z)$. The particles form an integer grid with a uniform shift, restricted to $(0,N)$. Relative to the common endpoint let $u\in(0,1)$ be the distance to the next grid point on its right. Up to null events,
$$
L_l=\lfloor m_l\rfloor+\mathbf1_{\{u>1-\{m_l\}\}},\qquad
R_r=\lfloor n_r\rfloor+\mathbf1_{\{u<\{n_r\}\}},
$$
where braces denote fractional parts. Thus the numerator in (3) is
$$
AB-\max(0,A+B-1)\ge0,
\qquad A=\{m_l\},\quad B=\{n_r\}.
$$
It is strictly positive whenever both masses are noninteger. For any $z$ between the extreme points $a,b$ of the support, positive mass lies on each side. Continuity from zero of the two interval masses produces open ranges of $l,r$ with both masses strictly between zero and one. Hence (2) gives $\rho(z)>0$ throughout $(a,b)$, including any putative gap or isolated zero.

## 3. The exact jumps and boundary powers

Now $Q$ is continuous on $[0,N]$ with $Q(0)=a$, $Q(N)=b$. Write $x_k=Q(k)$. Set $g=V-f$ and
$$
D(x,y)=-s\,\operatorname{sign}(x-y)|x-y|^{-s-1}.
$$
For $x=Q(j+u)$ with $0<u<1$, (1) and contact give, wherever $g$ is differentiable,
$$
g'(x)=\sum_{i\ne j}D(x,Q(i+u)). \tag{4}
$$
Indeed the quantile tuples lie in the support by continuity, and a coordinate derivative at contact equals that of the cost. The right side is continuous throughout each open unit-mass interval and has finite one-sided limits at its endpoints. Absolute continuity of $g$ therefore gives $C^1$ on each such interval with those endpoint slopes.

At $x_k$, $1\le k<N$, the partner lists from the left and right are respectively $\{x_1,\ldots,x_N\}\setminus\{x_k\}$ and $\{x_0,\ldots,x_{N-1}\}\setminus\{x_k\}$. As $V'$ is continuous this gives
$$
f'_+(x_k)-f'_-(x_k)
=s\big[(x_k-a)^{-1-s}+(b-x_k)^{-1-s}\big].
$$
Multiply by $F'(f(x_k))>0$ for the density jump. No other interior derivative jumps or nondifferentiabilities occur.

At the left endpoint,
$$
f'_+(a)=s\left[\int_a^b (y-a)^{-1-s}\rho(y)\,dy
-\sum_{i=1}^{N-1}(x_i-a)^{-1-s}\right]>0.
$$
The derivative of $V$ there follows by approaching from outside and using the zero-set bound. The integral is finite since $1/s>s$. It strictly exceeds the sum by comparison on each unit-mass interval with the value at its right endpoint. Reflection gives $-f'_-(b)>0$. Hence
$$
\rho(a+t)\sim \left(\frac{f'_+(a)}{p\Lambda}\right)^{1/s} t^{1/s}
$$
and likewise at $b$. This also shows the boundary order in Section 1 cannot be raised in general in dimension one.

Uniqueness and symmetry of the optimizing density, higher-dimensional support classification and the higher-dimensional plan questions are left open.
