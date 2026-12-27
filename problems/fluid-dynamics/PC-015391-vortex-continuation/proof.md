# PC-15391 · Trace gluing and a finite-array continuation criterion for vortex sheets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The problem asks for conditions permitting continuation or obstructing it. We give two tests. The first uses only the incident analytic branch. The second is necessary and sufficient in a finite-circulation one-sign class, uses finite arrays at successively finer scales, and does not assume a candidate post-singularity solution. No claim is made that all singularities pass either test.

Write $K(x)=x^\perp/(2\pi |x|^2)$, $u=K*\mu$. We use the unforced plane with no added harmonic velocity.

## A direct test using the incoming sheet

Suppose a positive closed analytic sheet moves regularly by Birkhoff–Rott up to $T$ exclusively, with finite circulation $M>0$, finite initial second moment and finite logarithmic energy. By regular motion we mean a smooth embedded curve with smooth strength on each compact preterminal interval, parametrized by circulation labels (equivalently with a fixed smooth weight in material labels). Neither a curvature bound as $t\uparrow T$ nor an arclength bound there is needed. The measures have a unique narrow trace $\mu_*$ as $t\uparrow T$.

**Reflection test.** If some orientation-reversing plane isometry $Q$ fixes $\mu_*$ as a measure, then the extension on $0<h<T$ given by
$$
 \mu_{T+h}=Q_\#\mu_{T-h}
$$
is a weak Euler continuation with circulation carried by analytic curves at every strictly later time in that interval. In particular, a terminal trace carried by a line suffices. If support on curves is also required at the singular instant, impose this on the trace itself. More generally a second incident branch with trace $\widetilde\mu_*$ can be used on the right exactly when $Q_\#\widetilde\mu_*=\mu_*$. The criterion is necessary as well as sufficient for this reflected gluing.

Here are the analytic details. For a compactly supported smooth scalar $f$ let
$$
 H_f(x,y)=\tfrac12 K(x-y)\cdot(\nabla f(x)-\nabla f(y)).
$$
Off the diagonal $|H_f|\le\|D^2 f\|_\infty/(4\pi)$. Antisymmetry of $K$ gives
$$
 \mu_t(f)-\mu_s(f)=\int_s^t\iint H_f\,d\mu_\tau d\mu_\tau\,d\tau .       \tag{1}
$$
For smooth sheets this follows by symmetric truncation in the principal-value integral. Testing with $|x|^2$ gives constant second moment, since the dot product vanishes (one may use cutoffs on compact preterminal intervals). Thus the measures are tight. Boundedness of $H_f$ gives a unique trace by the Cauchy criterion. The integral of $-\log|x-y|$ against pairs of circulation labels is constant. Differentiate under the integral on a compact regular interval, where the difference of two label velocities cancels the diagonal singularity by smoothness. Symmetrizing and then taking principal values gives twice the integral of a vector dotted with its perpendicular, hence zero. The negative part is bounded using the second moment. Thus the positive logarithmic energy is uniformly bounded up to $T$, including the trace by lower semicontinuity. The local energy observation below gives local square integrability of velocities.

Because $K(Qx-Qy)=-DQ\,K(x-y)$, reflection changes the sign of the right side of (1) in transformed tests. Time reversal supplies the other sign. The two weak identities glue with no boundary term precisely when the traces agree. This proves the reflection test. In particular it does not prescribe that a nonanalytic sheet evolve by solving a principal-value equation from its singular data.

## Local energy and weak momentum

For positive measures of bounded mass, $K*\mu\in L^2_{\rm loc}$ in space-time is equivalent to finiteness, locally in space and integrated in time, of the pair integrals of $\log^+(1/|x-y|)$. To see this, for sufficiency restrict the measure to a larger ball, solve the Dirichlet Poisson equation on a still larger disk, and use its Green energy. On the support the positive Green function equals $(2\pi)^{-1}\log(1/|x-y|)$ plus a bounded smooth term. The resulting gradient differs from the free-space gradient by a bounded field on the inner ball, including the contribution of the distant mass. For necessity multiply $\mu=\operatorname{curl}u$ by a smooth compact cutoff equal to one on the ball. Its $H^{-1}$ norm on a larger disk is controlled by the local $L^2$ norm of $u$ by integration by parts. Positivity and the same Green identity bound the local logarithmic integral. These Green energy assertions for measures follow by spatial convolution with a nonnegative smooth mollifier. Truncated logarithms pass by continuity and monotone convergence for necessity. For sufficiency the averaged logarithm is bounded above by $\log^+(1/|x-y|)+C$ by splitting at twice the mollifier diameter and scaling inside. The regularized gradients then have a weak $L^2$ limit.

Thus almost all time slices have no atoms. For such space-time fields (1) is equivalent to weak momentum against compact divergence-free tests. Spatially smooth $\mu$ and $u$ by the same convolution. For the smoothed fields the algebraic identity
$\operatorname{curl}\operatorname{div}(u\otimes u)=\operatorname{div}(u\mu)$
and antisymmetry give the symmetrized nonlinearity. The left side passes by strong local $L^2$ convergence, the right by boundedness of $H_f$, narrow convergence off the diagonal and absence of atoms, followed by bounded convergence in time. Compact divergence-free tests on the plane are perpendicular gradients of compact scalar tests. Scalar time factors and then smooth approximation give the full weak formulation. In particular (1) also forces matching traces in the gluing assertion.

## A necessary and sufficient test without reflection symmetry

Fix a duration $b>0$ after the trace, and write time in units of $b$, so the interval is $[0,1]$ and the right side of (1) gets the factor $b$. Consider positive continuations of the same finite mass with bounded second moment, locally square-integrable induced velocity in space-time and vorticity carried **almost every time** by a countable union of rectifiable curves. Support here means full circulation on that union, allowing closure points elsewhere. No bounded total length, single parametrization or continuous choice of branches is imposed.

Choose a countable $C^2$-dense set of smooth compact tests $f_i$ on increasing balls, smooth cutoffs $0\le\chi_j\le1$ equal to one on the ball of radius $j$ and zero beyond $j+1$, and put
$$
 V_{j,k}(x,y)=\chi_j(x)\chi_j(y)\min(k,\log^+(1/|x-y|)),\qquad
 H_f^{(n)}=H_f\min(1,n|x-y|).
$$
Use values $k\chi_j(x)^2$ and zero respectively on the diagonal. Both kernels are bounded continuous.

**Test.** There must exist finite bounds $B,E_j,L_j$ independent of resolution. For every integer $n\ge1$ the following finite-data requirements must be feasible for some integer $N\ge n$. Use $N+1$ finite positive atomic clouds $\alpha_0,\ldots,\alpha_N$ of mass $M$, each with second moment at most $B$. Require

1. For $i\le n$ and $0\le k\le N$,
$$
 \left|\alpha_k(f_i)-\mu_*(f_i)-
 \frac bN\sum_{l<k}\iint H_{f_i}^{(m_n)}\,d\alpha_l d\alpha_l\right|
 \le (1+\|D^2 f_i\|_\infty)/n.
 \tag{2}
$$
2. For $j\le n$, $N^{-1}\sum_{l<N}\iint V_{j,n}\,d\alpha_l d\alpha_l\le E_j$.
3. For each $j\le n$ all except a fraction $\le2^{-j}$ of $l<N$ admit a polygonal path starting in the ball of radius $L_j$ and of length at most $L_j$, whose closed $1/n$-tube carries mass $\ge M-2^{-j}$ of $\alpha_l$.

In (2) the integer $m_n\ge n$ is another unknown at resolution $n$. This permits the cutoff to adapt to the expanding list of tests. Polygonal feasibility involves only visiting selected cloud points within a prescribed tolerance, so unnecessary intermediate vertices can be removed by straightening between visits.

### Necessity

A continuation has a narrowly continuous representative by (1), tightness and the common second moment. The local energies give $E_j$ with room to spare. A countable union of rectifiable curves carrying the measure can at each such time be truncated to finitely many compact Lipschitz images losing less than $2^{-j-1}$ mass, and these can be concatenated by finite straight joins. The property of carrying a given mass on a curve with given length and starting bound is closed for narrow convergence. Indeed use constant-speed bounded parametrizations, Arzelà–Ascoli, then the closed-set bound on shrinking neighborhoods of the limiting image. Thus this condition is measurable in time. Increasing the length budget gives $L_j$ so that failure with these stricter mass thresholds has time measure below $2^{-j-1}$.

Fix $n$. Choose $m_n$ large so the integrated absolute kernel cutoff errors in the first $n$ tests are below $1/(4bn)$, using absence of atoms. For large $N$, sample the solution once in each interval $[l/N,(l+1)/N)$ and at the final endpoint. Continuity makes the Riemann sums for the finitely many cut-off kernels converge uniformly in the upper summation endpoint, and the difference between sampled and grid time values of each test tends uniformly to zero. Samples satisfying all the required exceptional fractions exist: independently uniform samples in the intervals have expected exceptional fractions below the stricter thresholds and variances at most $1/N$, so use Chebyshev and a finite union bound. Approximate these finitely many samples by finite clouds via fine spatial quantization on a large ball with the omitted tail sent to zero, allowing one unit of slack in $B$. All continuous test requirements persist within the remaining margins. The good curves stay in bounded balls and admit polygonal approximations with no greater length by joining sample points along them. Taking polygonal and spatial errors below $1/(3n)$ each preserves the tube conditions.

### Sufficiency

Extend the clouds as step functions of time. Subtracting two versions of (2) gives asymptotic equicontinuity of each tested integral, with bound $C_i(|t-s|+1/N+1/n)$. Tightness, diagonal compactness on rational times, and density therefore give a subsequence converging narrowly **uniformly in time** to a continuous path $\mu_t$ of mass $M$ and second moment at most $B$, starting at $\mu_*$. For each fixed $j,k$ the integrated $V_{j,k}$ bound passes to the limit for $n\ge\max(j,k)$, then $k\to\infty$ supplies the required local logarithmic energy.

For any fixed test $f_i$ and $0<r<1/2$ the near-diagonal region $|x-y|<r$ where $H_{f_i}$ can be nonzero lies in a fixed ball in both variables. Its time-integrated pair mass is at most $E_j/\log(1/r)$ for $j$ containing that ball and $n\ge\log(1/r)$, both before and after the limit. The nonlinearity is bounded. Remove this region by a continuous cutoff, pass to the limit and let $r\downarrow0$. This proves (1) and hence weak momentum.

For fixed $j$, the time set of good clouds infinitely often has measure at least $1-2^{-j}$ by the reverse Fatou inequality. At each such time extract uniformly converging bounded-speed paths along that subsequence. Since tube radii tend to zero, the limiting path carries mass at least $M-2^{-j}$ by the closed-set argument. Almost every time belongs to these sets for all sufficiently large $j$ by summability. The union of the corresponding paths carries all circulation. This proves the criterion. If condition 3 is imposed at **every** grid time including the endpoint, the same argument gives curve carriage at every time, a sufficient stronger version.

The second test is a compactness characterization rather than a finite terminating decision algorithm. For instance, ordinary convergence of discrete vortex measures with bounded logarithmic energy alone lacks test 3. A symmetry of the terminal trace permits the first construction with no array search. Neither test requires assuming that the post-singular sheet obeys classical Birkhoff–Rott dynamics.
