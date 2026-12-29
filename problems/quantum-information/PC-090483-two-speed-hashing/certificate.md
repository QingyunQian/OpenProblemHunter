# Directed certificate for the two-speed comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This note proves the enclosures used in [the theorem](proof.md). The complete numerical inputs are the [26 rows and 501 signed adjustments](shape_table.h). The [prior verifier](prior.cpp) checks the entire four-letter simplex. The [terminal verifier](survival.py) integrates the survival probabilities. The [replay instructions](log.md) give the expected integer outputs.

## 1. Curvature between control nodes

Use $z\in[7/40,4/5]$ with spacing $1/V$, $V=800$. This includes both required endpoints, $635945/800000$ and $635946/800000$. Follow the control convention in §5 of the proof. For any prior $w$, put $T=1-\max_i w_i$ and $B=\lambda J_b$. Write $\mathcal D=(1+3z)(1-z)$. We will use
$$
                        \frac{\partial^2 N}{\partial z^2}\ge -200 T           \tag{9}
$$
within each open node interval. A point mass has $N=0$, so suppose $T>0$.

First, on this entire range,
$$
 \begin{array}{ll}
 0\le I'\le8T,&0\le I''\le32T,\qquad I'''\ge-27T,\\
 |R'|\le66T,& R''\ge-264T.
 \end{array}                                                       \tag{10}
$$
Primes in §1 denote $z$ derivatives. For $d_i=4w_i-1$,
$$
 I'=\tfrac14\left(3\ln r-\sum_i d_i\ln(1+zd_i)\right).
$$
Starting at the point mass on the largest letter, the first $d_i$ decreases by $4T$ from $3$ to a nonnegative number, while the other three increase by a total $4T$ from $-1$. The change of the displayed expression is bounded in absolute value by $T$ times the range of the derivative in $d$ of $d\ln(1+zd)$. This derivative is increasing, of range $\ln r+3z/(1+3z)+z/(1-z)<8$, using $r\le17$. For $I''$ use the same argument for $d^2/(1+zd)$. Its derivative has range
$$
 \frac{(1-z)^{-2}-(1+3z)^{-2}}{z}=\frac{8(1+z)}{\mathcal D^2}<32 .
$$
Indeed $\mathcal D\ge17/25$. Convexity of mutual information in the channel follows from joint convexity of relative entropy. This gives $I''\ge0$ since the channel is affine in $z$, and $I'(0)=0$ gives $I'\ge0$. For $I'''$ the varying sum has **positive** sign with summands $d^3/(1+zd)^2$. The derivative $d^2(3+zd)/(1+zd)^3$ is nonnegative and at most $27$ on $0\le d\le3$. Only the first summand can decrease, proving the bound. Now use $R=\mathcal D I'$, $|\mathcal D'|\le14/5$, $\mathcal D''=-6$, $\mathcal D\le4/3$.

For a pair of mass $m$ and bias $\xi$ its contribution to $B''$ is
$$
          \frac{m(1-\xi^2)}
          {4\lambda^3(1-b^2)(1-b^2\xi^2)} .
$$
This follows by differentiating $\lambda m[d(z/\lambda)-d(z\xi/\lambda)]$ with $\lambda=(1+z)/2$. The sum of $m(1-\xi^2)$ is at most $6T$, allowing $4T$ for pairs containing the largest letter and the entire mass $2T$ for the others. Thus
$$
 0\le B''\le\frac{12(1+z)}{\mathcal D^2}T\le47T .
$$
The same bound holds down to zero, since $\mathcal D\ge17/25$ on $[0,4/5]$. Then $B(0)=B'(0)=0$ gives $B'\le47zT$, $B\le47z^2 T/2$.

The program checks $0<h<.03$, $0<\omega<.11$, $|\omega'|\le.5$, $|h'|\le.3$ and $(F+3c)'\ge0$. For $h=c/z$, $c$ is affine and $h'$ is a constant divided by $z^2$, so it suffices to test its left limit within each interval. Also $|h''|\le.6/z$. The positive coefficient $F+3c$ is affine, so $(F+3c)I$ is convex by (10). The contribution to a lower bound for $N''$ from $-(1+h)B$ costs at most
$$
   \left(1.03\cdot47+.6\cdot47z+.3\cdot47z\right) T .
$$
The contribution from $\omega R$ costs at most $(.11\cdot264+66)T$. The other terms are affine, including the mixture $x\mathbb E_g J_g$. This proves (9). Linear interpolation costs at most $200 T/(8V^2)$ between nodes.

## 2. Reducing the prior to one total mass and three proportions

Here $z$ is a node. Write the prior as
$$
 (a,Tp_1,Tp_2,Tp_3),\quad a=1-T,\quad \sum_i p_i=1,\quad
 0<T\le3/4,\quad a\ge Tp_i .
$$
The local $a$ in this note denotes a probability. Set $D_r=r-1$ and use
$$
 \begin{aligned}
 Y(t)&=f(1+D_r t),& U(t)&=(4t-1)\ln(1+D_rt),\\
 j_s(t,u)&=(t+u)[d(s)-d(s(t-u)/(t+u))],\\
 P(t,u)&=x j_g(t,u)-(1+h)\lambda j_b(t,u).
 \end{aligned}
$$
The terms with $tu=0$ in $j_s$ vanish. At every node the code checks
$$
 (1+h)\lambda b^2\ge x g^2,\qquad
 (1+h)\lambda b^2(1-g^2)\ge xg^2(1-b^2).                       \tag{11}
$$
Consequently $P$ is convex. The second derivative of the function of bias inside the homogeneous perspective is
$$
             \frac{(1+h)\lambda b^2}{1-b^2\xi^2}
                      -\frac{xg^2}{1-g^2\xi^2}.
$$
Its numerator after clearing denominators is affine in $\xi^2$, with endpoints nonnegative by (11).

For clarity, the expression tested at fixed $T$ and $p$ is the following exact expansion of (7) in the proof.
$$
 \begin{aligned}
 \frac NT={}&C_0+\sum_i C_1(p_i)+\sum_{i<j} C_2(p_i,p_j),\\
 C_0={}&\frac{(F+3c)(Y(1)-Y(a))}{T(r+3)}-\frac{2F f(a)}T
    +\frac{4r\omega(U(1)-U(a))}{T(r+3)^2}+2c\ln T,\\
 C_1(u)={}&\frac1T\left[(F+c)f(a+t)-\frac{F+3c}{r+3}Y(t)
         -\frac{4r\omega}{(r+3)^2}U(t)+P(a,t)\right]+c f(1-u),
                                      \qquad t=Tu,\\
 C_2(u,v)={}&F[f(u+v)-f(u)-f(v)]+P(u,v).
 \end{aligned}                                                    \tag{12}
$$
For the tail pairs in $A$, their normalized masses are $1-p_i$, summing to two. In $D$ the $T\ln T$ terms from the tail pairs cancel those from the three individual tail letters.

## 3. Curvature in the total mass

Use $T_j=\min(j^2/M^2,3/4)$ for $M=192$, stopping at the first $3/4$. For fixed proportions interpolate **$N$** on an interval with lower bounds $t_0$ for $T$ and $a_0$ for $a$. Let
$$
 v=(1+D_r t_0)^{-1},\quad w=(1+D_r a_0)^{-1},\quad
 q=\begin{cases}v^2,&D_rt_0\le1,\\1/(4D_rt_0),&D_rt_0\ge1.\end{cases}
$$
A lower bound for the second derivative of $N$ with respect to $T$ is $-C$, with
$$
 C=\frac{2F}{a_0}
 +\frac{(F+3c)D_r^2}{r+3}(v+w)
 +\frac{4r\omega D_r}{(r+3)^2}\big[4(v+w)+(r+3)(q+w^2)\big].     \tag{13}
$$
In fact $P$ is convex, the leading tail entropy differences in $T C_2$ are linear in $T$, and the terms $(F+c)f(a+t)$ and $2c T\ln T$ are convex. The remaining negative contributions use $f''(a)=1/a$ and
$$
 Y''(t)=\frac{D_r^2}{1+D_r t},\qquad
 U''(t)=D_r\left(\frac4{1+D_rt}+\frac{r+3}{(1+D_rt)^2}\right).
$$
For tail terms the chain rule contributes $p_i^2$. With $L=D_r t_0$, use
$$
 \sum_i\frac{p_i^2}{1+Lp_i}\le v,\qquad
 \sum_i\frac{p_i^2}{(1+Lp_i)^2}\le q,
$$
bounding one factor $p_i/(1+Lp_i)^j$ by its maximum for $0\le p_i\le1$. This proves (13) even along parts of an interval where the first letter ceases to be largest.

The interpolation error divided by $T$ is bounded by
$$
 \frac C2\frac{(T-T_j)(T_{j+1}-T)}T
 \le\frac C2(\sqrt{T_{j+1}}-\sqrt{T_j})^2\le\frac C{2M^2}.
$$
The same bound holds in the first interval by continuity of $N$ at the point mass, where $N=0$. Thus at each positive level the verifier adds to (12) both $200/(8V^2)$ and the larger cost $C/(2M^2)$ for the incident intervals.

## 4. The triangle of proportions

For fixed $T>0$, adding $K\sum_i f(p_i)$ to $N/T$ gives a convex function, with
$$
 K=2F+(F+3c)z+\frac{4r\omega}{(r+3)^2}\left(4+\frac{r+3}4\right).
$$
Here $2F$ cancels the negative $f$ terms of $C_2$. The two other summands suffice for the negative $Y,U$ terms because $tY''(t)\le D_r$ and $tU''(t)\le4+(r+3)/4$. All terms left are convex by (11) and convexity of $f$. Boundary values follow by continuity.

For a triangle with coordinate intervals $[i/G,(i+l)/G]$ and similarly for $j,k$, put $G=2048$. The chord error of $f$ on the first interval is at most
$$
 e(i,l)=
 \begin{cases}l^2/(8 iG),& i>0,\\3l/(8G),&i=0.\end{cases}
$$
For $i>0$ use the second derivative, and at the origin use $1/e<3/8$ for Euler's number $e$. All vertices have each coordinate at one of its two endpoints. Barycentric interpolation therefore bounds $N/T$ by the maximum at the three vertices plus $K[e(i,l)+e(j,l)+e(k,l)]$.

In the verifier a triangle has $i+j+k+e_0 l=G$ with $e_0=1$ or $2$. Its vertices have $e_0$ of their three coordinates at upper endpoints. Start with $i=j=k=0$, $l=G$, $e_0=1$ and bisect all three edges whenever the preceding bound does not yet suffice. The four subtriangles are the three corner triangles with unchanged orientation and the middle one with reversed orientation. By symmetry it suffices to consider ordered coordinate minima $i\ge j\ge k$, since all permutations give the same inequalities and sorted coordinates lie in these triangles up to shared edges. The code may omit a triangle if $(i/G)T-a>4/M$. A neighboring level is at distance less than $2/M$ and the slope of $p_1 T-a$ is at most two. Thus a prior in an incident interval with $a\ge Tp_1$ cannot need this triangle. The verifier proves the required bound everywhere else.

## 5. Integer arithmetic

[prior.cpp](prior.cpp) uses enclosures with endpoints in units $2^{-48}$. Sums and differences are exact and products use signed 128-bit intermediates with outward rounding by arithmetic shifts. The verification build uses C++20 and signed-overflow traps. Quotients have positive denominators, and truncation toward zero is enlarged by a unit on either side. Evaluation of $f(0)$ returns zero. Repeated scalar terms at one level and pair terms at one node use cached upper endpoints in (12).

For an endpoint logarithm scale by an exact power of two into $[1,2]$. With $t=(x-1)/(x+1)$ use twice the first 18 positive terms of $\operatorname{atanh}t$. The omitted part is at most $18/(8\cdot37\cdot3^{37})$, less than a unit of the working scale. All intermediate operations in this lower bound round down. The error in $t$ is at most one unit, that in $t^2$ at most two. The successive odd powers have errors at most three units by induction, since $t^2\le1/9$, each true odd power is at most $1/3$, and a product loses less than one additional unit. Dividing by each odd denominator adds at most one unit, so 160 units cover the error. The multiple of $\ln2$ is evaluated by interval arithmetic.

The [record](verified.txt) includes a negative control. At node $z=1/2$ increase $\omega$ by $0.005$ and take $T=(57/192)^2$ with proportions $(1472,288,288)/2048$. Direct evaluation of (7) on this single prior, without interpolation penalties, gives a strictly positive **lower** endpoint.

## 6. Terminal integration

Put $L=x\mathbb E_g\sqrt{1-g^2}$ and define $P(z),J(z)$ as terminal plane and one-line probabilities starting from an intact site at $z$. By taking the initial infinitesimal step, using $\operatorname{sech}u$ for survival of a newborn binary observation, we obtain
$$
 P'=-A_1 P,\qquad J'=-A_1 J+B_1,\qquad
 A_1=\rho(3z-F)/\mathcal D,\quad B_1=\rho L/\mathcal D,
 \qquad (P(0),J(0))=(1,0).
$$
The direction of integration here goes from lower to higher starting biases. In each cell of width $1/N_0$ with $N_0=800000$, the [Python verifier](survival.py) bounds $A_1/N_0$ from below by $l$ and $B_1/N_0$ from above by $u$. The upper endpoints of the solutions then update by $P/(1+l)$ and $J/(1+l)+u$, using $\exp(-l)\le(1+l)^{-1}$ and discarding damping of the new contribution.

Use the minimum of the two endpoint values for a lower bound on $\mathcal D$, and the left value plus $2/N_0$ for an upper bound. In the tabulated region $3z-F$, $c$, $\omega$ and $L$ are affine on each cell, with $L$ evaluated from upper square roots at the nodes. Hence their needed extrema are at endpoints. The ratio $h=c/z$ is monotone within a cell. Bound $\rho=1/(1+h-\omega)$ using the two separate ranges.

In the first region $L=z\operatorname{sech}u$ with $u\tanh u=\tfrac12\ln r$. Take the right endpoint for $z$ and the left for $u$ to bound $L$ from above. The floating-point Newton calculation merely proposes a lower bound $q\ge1$ for $\exp u$. The verifier requires an upper bound on $(\ln q)(q^2-1)/(q^2+1)$ to be at most a lower bound for $\tfrac12\ln r$. Only this integer test is used to justify $\operatorname{sech}u\le2q/(q^2+1)$.

The integration scale is $10^{19}$ and divisions are rounded in the indicated directions. Logarithms use 24 terms instead of 18. The omitted tail $18/(8\cdot49\cdot3^{49})$ is less than one unit. As above 193 units suffice after rescaling into $[1,2]$, before adding at most eight evaluations of the same lower bound for $\ln2$. The allowance of 4096 units includes the whole scaling cost. At cells 635945 and 635946 the verifier computes upper bounds on the individual entropy summands in bits by using the lower bound for $\ln2$ in the denominator. This yields the two margins in (8) and the corresponding margins at the second endpoint.
