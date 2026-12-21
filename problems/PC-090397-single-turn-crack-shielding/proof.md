# A uniform midpoint exclusion and a near-two-peak stability estimate

Qingyun Qian and Huai-Ming Yu · PC-90397 · Partial result

**Correction.** The previous global conclusion and uniqueness claim are withdrawn. Its clipped mesh could violate the lower wall comparison, its top wall could displace the physical interface, and its corner and strip cutoffs did not prove full coverage. We replace the first two arguments completely. We discard both small-deficit budgets and prove a different comparison there. The earlier trajectory records a superseded attempt.

## Reduction and theorem

For each $p \in \mathcal{A}$ and $\delta \in (0, 1)$, let $C_\delta(p)$ be the minimum of $\int |\nabla u|^2\,dx\,dy$ over real $H^1$ functions on the cylinder $(0, 3) \times (\mathbb{R}/2\pi\mathbb{Z})$ with trace $1$ at $x = 0$, $0$ at $x = 3$, and $0$ along the crack graph $\{y = p(x),\; \delta \le x \le 3\}$. As established in the problem proposal (`#3419`), the leading relative crack-tip shielding by the old path is
$$B(p) = \lim_{\delta \downarrow 0} \log(1/\delta)\!\left(1 - \frac{G_\delta(p)}{G_\delta(0)}\right) = \frac{\pi}{2}\, D(p),$$
where $D(p) := \lim_{\delta \downarrow 0}\big(C_\delta(p) - C_\delta(0)\big)$ is the renormalized Dirichlet energy excess of the slit domain
$$\Omega_p := \{(x, y) \in \mathbb{R}^2 : 0 < x < 3,\; p(x) < y < 2\pi + p(x)\}$$
relative to the straight rectangle $\Omega_0 := (0, 3) \times (0, 2\pi)$. Equivalently (`#3419` §7), decomposing $\Omega_p = \Omega_p^- \cup \Omega_p^+$ along the vertical interface $x = 1$ (where $\Omega_p^- = (0, 1) \times (0, 2\pi)$ is fixed for all $p \in \mathcal{A}$) and eliminating the harmonic extension on $\Omega_p^-$ via the exact Dirichlet-to-Neumann (DtN) operator at $x = 1$ gives the finite, non-singular variational representation
$$D(p) = \min_{u \in \mathcal{V}(\Omega_p^+)} \mathcal{E}_p(u),$$
where $\mathcal{V}(\Omega_p^+) := \{u \in H^1(\Omega_p^+) : u = 0 \text{ on } \partial\Omega_p^+ \setminus \{x = 1\}\}$ and
$$\mathcal{E}_p(u) := C_* + \pi \sum_{k=1}^{\infty} \big(d_k f_k(u)^2 - 2\ell_k f_k(u)\big) + \iint_{\Omega_p^+} |\nabla u|^2\,dx\,dy,$$
with Fourier sine trace coefficients $f_k(u) := \frac{1}{\pi}\int_0^{2\pi} u(1, y)\sin\!\left(\frac{ky}{2}\right)dy$, DtN symbols
$$a_k := \frac{k}{2}, \qquad d_k := a_k \coth(a_k), \qquad \ell_k := \begin{cases} \dfrac{2}{\pi\sinh(a_k)}, & k \text{ odd}, \\[6pt] 0, & k \text{ even}, \end{cases}$$
and exact constant
$$C_* := \sum_{m=0}^{\infty} \frac{8}{\pi(2m+1)}\!\left(\coth\!\left(\frac{2m+1}{2}\right) - \coth\!\left(\frac{3(2m+1)}{2}\right)\right) = 2.793526204464593\dots$$
Let $P \in \mathcal{A}$ be the single-turn tent history:
$$P(x) := \begin{cases} 0, & 0 \le x \le 1, \\ \min(x - 1,\; 3 - x), & 1 \le x \le 3. \end{cases}$$


We use the reduction of [Zhang and Cui, #3419](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419) above. Only the reference inequality $D(P)>0.09080929$ from [Titov, #3654](https://github.com/OpenRSI-Foundation/physics-commons/issues/3654) is needed for part I. For part II we also use the two-peak estimate of [Zhang and Cui, #3716](https://github.com/OpenRSI-Foundation/physics-commons/issues/3716). No previous computer certificate in this directory is presumed valid.

Reflect if necessary so $p(2)\ge0$. Put $h=P-p$, $d=h(2)$ and $Q_d=P-(d-2|x-2|)_+$ on the moving part. The function $h$ is nondecreasing on $[1,2]$, nonincreasing on $[2,3]$, and 2-Lipschitz. In particular $0\le h\le d$, $p\le Q_d$ and $d=0$ forces $p=P$ in this orientation.

* **I.** For $1/64\le d\le1$ we obtain $D(p)<0.09080000<D(P)$ over the full admissible class. This narrows the possible midpoint interval from [#3573](https://github.com/OpenRSI-Foundation/physics-commons/issues/3573)'s $|p(2)|>17/24$ to $|p(2)|>63/64$.
* **II.** For $0<d<1/64$ the comparison is also strict if $\|Q_d-p\|_\infty\le d^{4/3}/200$, without any support assumption. No general comparison on the remaining set is claimed. The existential small neighborhood in #3654 remains applicable separately.

## I. Exact geometric cover

Use the seven checkpoints $1,42/32,52/32,59/32,2,74/32,3$. Store intervals for the five interior values of $h$ in that order. Both endpoint intervals equal $[0,0]$. Start with a common range $[0,b]$ except $d\in[a,b]$, on each of $[3/64,1]$ and $[1/64,3/64]$. On an increasing cell $[x,y]$ the two values obey $0\le h(y)-h(x)\le2(y-x)$, with reversed endpoints on a decreasing cell. Every update in tighten_exact just intersects with consequences of these inequalities. Early termination of tightening can only retain excess boxes. The two closed children share the split point. The original tree gives 220 and 18 leaves. We further split using data/paths.txt in depth-first order. Each digit $2i+s$ splits coordinate $i$ at its exact current midpoint, taking side $s$ (0 left, 1 right). A dash means no further split. The recursion demands both nonempty children and exhausts the file. The 261 terminal tests therefore cover both closed ranges. We reuse only the original tree topology and split points.

With endpoint ranges $[l,u],[r,v]$, use for $x\le z\le y$ on the increasing side
$$
 h_-=\max(l,r-2(y-z)),\qquad h_+=\min(v,u+2(z-x)).
$$
On the decreasing side use $\max(r,l-2(z-x))$ and $\min(u,v+2(y-z))$. These bound $h$ pointwise. Every interior switch is added as a rational mesh node, so interpolation is exact. There is no sag adjustment. Thus the domain between $L=P-h_-$ and $2\pi+U=2\pi+P-h_+$ lies **inside** the true domain. Both offsets vanish at $x=1,3$. Extension by zero across the artificial walls is admissible and leaves the full trace on $[0,2\pi]$ at $x=1$. In particular the first original box has $L(253/128)=1000/1024>999/1024$, allowing the reviewer's example with $d=49/1024$.

## Continuous trial bound on every box

Use the physical map $y=L(x)+H(x)s$ with $H=2\pi+U-L$, $0\le s\le1$. The code checks $H>5$. Each trial is continuous bilinear on each computational rectangle. A numerical sparse solve proposes values. The **actual** values used in the proof are signed integers divided by $S=2^{36}$, with all homogeneous boundary values checked. No solve error estimate is required.

On a cell of widths $R,\Delta$ let $\xi,\zeta$ be unit coordinates and the value times $S$ be $u_{00}+a\xi+b\zeta+t\xi\zeta$. Set $C=L'+(U'-L')s=c_0+c_1\zeta$ and $H=(1-\xi)p+\xi q$ locally. The integral times $S^2$ is the average over the unit square of
$$
 \frac{\Delta H}{R}(a+t\zeta)^2-2C(a+t\zeta)(b+t\xi)
 +\frac{R}{\Delta H}(1+C^2)(b+t\xi)^2.
$$
Integrate the first two terms exactly. For the last use $1/H\le(1-\xi)/p+\xi/q$ by convexity. The $\xi$ averages with these two weights before division by $p,q$ are $(6b^2+4bt+t^2)/12$ and $(6b^2+8bt+3t^2)/12$. In energy(), $M=n^2/2$, $Y_j=Ms_j$ are integers and $c,f$ are $M c_0,M c_1$. The column sums e3 and e4 round positive terms upwards by integer ceiling division. With e1 and e2 the resulting upper bound per column is
$$
 \frac{(p+q)e_1/R-e_2+R(e_3/p+e_4/q)/6}{6MS^2}.
$$
All geometry, splitting and these sums use exact rationals or unbounded integers. The remaining operations use mpmath.iv at 40 decimal digits. The only floating proposal entering this step is first converted to the exact nodal integers.

## Physical trace and tails

Write $V_j$ for the first row of nodal integers, $q_j=V_{j+1}-V_j$, $m_j=Y_{j+1}-Y_j$ and $s_j=Y_j/M$. Two elementary integrations give
$$
 f_k=\frac{2M}{S\pi^2 k^2}\sum_j q_j\frac{\sin(k\pi s_{j+1})-\sin(k\pi s_j)}{m_j},\qquad
 \sum_{k\ge1}(k/2)^2 f_k^2=\frac{M}{2\pi^2 S^2}\sum_j q_j^2/m_j.
$$
The cached sines, scaled by $2^{88}$, have checked error at most two integer units each. Each integer division rounds down with error below one. Hence the symmetric error allowance $4\sum|q_j|+n$ suffices before rescaling. The finite sum uses $K=3n\ge192$. The quadratic tail is bounded by $2.000002\pi/K$ times the remaining Parseval sum since $\coth(k/2)<1.000001$. The trace is bounded by 2, so $|f_k|\le4$. The absolute linear tail is at most $32e^{-(K+1)/2}/((1-e^{-1/2})(1-e^{-K}))<10^{-30}$. In $C_*$ the omitted terms starting at 81 sum to less than $10^{-30}$ by $\coth(k/2)-1=2/(e^k-1)$. These two allowances are added separately.

The attached per-leaf intervals enclose **upper bounds**. The largest right endpoint is below 0.09080000. The program requires this on every leaf. Changing the candidate solver is harmless provided all checks still pass.

## II. A one-sided deformation estimate, independent of the corner construction

For two admissible ordered paths $p\le q$ put $\eta=\|q-p\|_\infty\le1/64$. We prove
$$
 D(p)-D(q)\le 2.4\pi\eta.
$$
Work at positive tip gap $\delta$ with the actual minimizer $u$ for $q$, $0\le u\le1$. Set $w=\min(1,(x-\delta)_+/(1-\delta))$. Testing the weak equation with $wu$ gives
$$
 \int w|\nabla u|^2=-\int u w' u_x
 =\frac{\int u(\delta,y)^2\,dy-\int u(1,y)^2\,dy}{2(1-\delta)}
 \le\frac{\pi}{1-\delta}.
$$
This estimate is uniform despite the divergence of the unweighted integral.

On the cut-open strip for $x\ge\delta$ let $T(y)$ be zero below 1, one above $2\pi-1$, and affine in between. Use $(x,y)\mapsto(x,y-\eta w^2T(y))$, leaving the uncut portion unchanged. The bottom wall is fixed and the top drops by $\eta w^2$. For $x\ge1$ this gives an inner domain for $p$ since $q-\eta\le p\le q$. For $\delta\le x\le1$ both cracks are straight, and the narrowed strip also fits. The map agrees with the identity at the join. The transported function extends by zero and has the required traces, including along the true crack after identifying the cylinder. A bounded continuous piecewise Sobolev trial away from the tip with finite gradient has no additional point obstruction there, or one can remove the point with logarithmic cutoffs.

Write $a=\eta w^2 T'$, $b=2\eta w w'T$. The transported energy matrix has diagonal entries $1-a,(1+b^2)/(1-a)$ and off-diagonal entry $b$. Its excess over identity as a quadratic form is bounded by $|b|+(a+b^2)/(1-a)$. Thus the excess is at most $\eta w$ times
$$
 \frac{2}{1-\delta}+
 \frac{1/4+4\eta/(1-\delta)^2}{1-\eta/4}
$$
using $T'\le1/4$. The limiting coefficient is less than 2.4. Apply the weighted estimate, subtract the same straight reference, then pass to the limit. This proves the comparison without an assumption on the rate of change of the wall gap.

By #3716, $(B(P)-B(Q_d))/d^{4/3}>0.06212$, so $D(P)-D(Q_d)>0.039 d^{4/3}$. Since $2.4\pi/200<0.039$, the stated tube follows. For example, one may increase the deficit of $Q_d$ by taking the maximum of its deficit and $\min(2(x-1),2(3-x),d^{4/3}/200)$ on $[1,3]$. This perturbation extends to both ends and is admissible.

**Remaining gap.** For arbitrarily shaped paths outside this tube with $0<d<1/64$, part I does not apply and part II alone gives no sign. In particular no disk in the old proof is being used to cover the removed strip. The reviewer's point at horizontal displacement $0.6d$ and vertical displacement $-0.39d$ has squared radius $0.5121d^2>d^2/2$. The old join argument cannot certify the reported budgets.
