# PC-2563 · A finite set of crossing planes recovers the full entropy rate of a linear kinetic diffusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Corrected transition-frequency entropy-production bounds for position-observed underdamped Langevin systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-002563/)

**Full solution**

For any stable affine position force on Euclidean space and unknown positive definite symmetric drag and velocity diffusion, finitely many signed planes, half-plane tags and short first-recrossing slopes recover the stationary Gaussian law, both matrices, the force and the full velocity-reversal entropy rate. A family with arbitrarily small entropy rate at fixed stationary law shows why even all crossing row sums cannot replace waiting-time information.

The question allows a stated class. The force is affine, with no requirement of a conservative stiffness or isotropic temperature. The result is for exact frequencies in continuous time, including a right-hand limit at zero duration. The finite number of position tags does not imply a finite-sample guarantee.

## Exact recovery with a fixed finite detector

Consider unit masses on $\mathbb R^d$ with
$$
 dX=V\,dt,\qquad dV=[-K(X-m)-\Gamma V]dt+\sqrt{2D}\,dW.
$$
The phase-space drift matrix is Hurwitz. The matrices $\Gamma,D$ are symmetric positive definite, and $K$ need not be symmetric. All coefficients and $m$ may be unknown. This includes coupled particles with separate axis temperatures and drags. For the more general matrix model I use entropy production defined by stationary path relative entropy per time under reversal with velocity negation.

The stationary law is Gaussian with positive definite covariance, by stability and controllability from the velocity noise. Set
$$
 C=\operatorname{Cov}X,\quad A=\operatorname{Cov}V,\quad B=\operatorname{Cov}(V,X),\quad
 M=BC^{-1},\quad S=A-BC^{-1}B^\top .
$$
Stationarity implies $\mathbb E V=0$, $\mathbb E X=m$ and $B+B^\top=0$.

Observe all directed crossings of planes $n^\top X=b$ for
$$
 n=e_i\quad\text{or}\quad (e_i+e_j)/\sqrt2\ (i<j),\qquad b\in\{-h,0,h\}
$$
with any fixed $h>0$. On $X_i=0$ also record the signs of the other coordinates. Reversal preserves the plane and position tags, and reverses the crossing direction. There are finitely many classes and no continuous marks.

The observed trajectories have $C^1$ positions. There are almost surely no grazing contacts with a fixed plane on compact time intervals, by the bounded one-time density criterion for differentiable Gaussian processes. One direct proof uses a mesh of width $\delta$. A tangency would put a mesh value within $\delta$ times the derivative modulus of continuity at $\delta$ of the level. On the event this modulus is at most $\epsilon$, a union bound costs $O(\epsilon)$, and the complementary probability tends to zero for fixed $\epsilon$. Intersections of distinct nonparallel planes are also avoided, by bounding the speed and using the bounded joint density, giving mesh probability $O(\delta)$ in total. Hence crossings are isolated and locally finite. Ergodicity ensures further events. The intensity of each tag is the sum of its outgoing pair frequencies integrated over duration.

### The stationary law from rows alone

Let $R_n(b)$ denote the total positive crossing intensity at that plane. Put $c=n^\top Cn$, $a=n^\top An$ and $\mu=n^\top m$. The normal position and velocity are independent by skewness of $B$. The positive crossing measure is the stationary density restricted to the plane times **positive normal speed**. This is Rice's formula, also obtained by integrating the positive normal displacement through a narrowing slab. Thus
$$
 R_n(b)=\frac1{2\pi}\sqrt{a/c}\exp[-(b-\mu)^2/(2c)].
$$
It follows that
$$
 c=\frac{-h^2}{\log[R_n(h)R_n(-h)/R_n(0)^2]},\qquad
 \mu=\frac{c}{2h}\log\frac{R_n(h)}{R_n(-h)},\qquad
 a=c[2\pi R_n(0)]^2e^{\mu^2/c}.
$$
The listed normals determine $C,A,m$ by polarization. For $i\ne j$ subtract the negative crossing rate from the positive one on $X_i=0,X_j>0$. The result is
$$
 \mathbb E[V_i\delta(X_i)1_{\{X_j>0\}}]=B_{ij}p_{X_i,X_j}(0,0).
$$
Indeed Gaussian integration by parts against smoothed tests differentiates the first factor with coefficient $B_{ii}=0$ and the second with coefficient $B_{ij}$. The pair density is known and strictly positive. This gives $B$, hence the entire stationary distribution. Every untagged plane separately has zero signed flux.

### The missing noise matrix from successive events

For each zero-offset plane sum the frequencies of a positive crossing of that plane followed **as the next recorded event** by a negative crossing of the same plane within time $t$. Call the cumulative intensity $H_n(t)$. Put $p_n=p_{n^\top X,n^\top V}(0,0)$. Then
$$
 \lim_{t\downarrow0}\frac{H_n(t)}t=C_*\,p_n\, n^\top Dn,\qquad
 C_*=\mathbb E[Z^2],\qquad Z=\sup_{0\le r\le1}
 \left(-\int_0^1 W^{(1)}_{ru}\,du\right), \tag{1}
$$
where $W^{(1)}$ is standard one-dimensional Brownian motion. The $r=0$ term is zero. This universal constant requires no system parameter. It lies between $1/6$ and $1$ by taking $r=1$ and the positive part for the lower bound, and the Brownian running maximum for the upper bound. Equivalently it is a limit of finite Gaussian integrals using nested dyadic sets of $r$, by monotone convergence. The short-return mechanism is due to earlier work, including [#16764](https://github.com/OpenRSI-Foundation/physics-commons/issues/16764) in rotational traps and the Gaussian zero-spacing results of Longuet-Higgins and [Wong](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1968/ERL-m-245.pdf). I supply the array version and need no numerical evaluation of $C_*$.

To prove (1), condition the positive crossing measure on the phase point at time zero. Write $d_n=n^\top Dn$ and set the normal launch speed to $\sqrt{2d_nt}\,w$, $w>0$. The flux weight times the speed differential becomes $2d_n t\,w\,dw$. At fixed $w$ and fixed tangential coordinates, the normal velocity path up to time $tr$, divided by $\sqrt{2d_nt}$, converges in law uniformly in $r\in[0,1]$ to $w+W^{(1)}_r$. This follows by Brownian scaling and the linear drift integral, which after rescaling is $O_{\mathbb P}(\sqrt t)$ on that interval. The scaled displacement divided by elapsed scaled time $r$ is the running average of that velocity path, continuously extended to $r=0$. The map from continuous velocity paths to their running averages is a supremum-norm contraction. Thus the recrossing probability tends to $\Pr(Z>w)$ for each continuity point of the supremum $Z$ in (1). The distinction between touching and passing does not matter at these values. At almost every initial point of the plane the distance to all other planes is positive, so competition from another recorded event vanishes in this limit.

For domination, let $\xi$ collect the tangential initial coordinates, including tangential velocities. A return requires a normal velocity change at least the launch speed. The linear equation and Gronwall bound the full velocity change by
$$
 C t(1+|\xi|+\sqrt t\,w)+C\sqrt t\,U
$$
at small times, where $U$ is the supremum norm of a standard vector Brownian path up to time one in rescaled coordinates. Absorbing the $t w$ term after division by $\sqrt t$ forces $w\le C'(1+|\xi|+U)$. The stationary density is bounded by $C''e^{-c'|\xi|^2}$ uniformly in normal speed. Together these dominate the weighted integral, because $U$ has a finite second moment. Integrating out $\xi$ at zero speed yields $p_n$. Finally $2\int_0^\infty w\Pr(Z>w)\,dw=\mathbb E Z^2$, proving (1). The speed factor is essential for both the power of time and the coefficient.

Polarization now gives $D$. The method uses a fixed array, in contrast to the refining periodic grids of [#10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/10879) or the fast flights on rings of [#7269](https://github.com/OpenRSI-Foundation/physics-commons/issues/7269).

### Recovering the drift and the entropy rate

The mixed and velocity covariance equations are
$$
 KC=A-\Gamma B,\qquad KB^\top+BK^\top+\Gamma A+A\Gamma=2D.
$$
Elimination gives
$$
 \Gamma S+S\Gamma=2D-MS-SM^\top. \tag{2}
$$
For example substitute $K=(A-\Gamma B)C^{-1}$ and use $MA+AM^\top=MS+SM^\top$ by skewness of $B$. In the eigenbasis of $S$ divide entry $ij$ of the right side by $s_i+s_j>0$. This determines $\Gamma$ uniquely and then $K$.

With $Y=X-m$ the answer in units of Boltzmann's constant is
$$
 \boxed{\ \Sigma=\mathbb E\|\Gamma V-D S^{-1}(V+MY)\|^2_{D^{-1}}\ },\qquad
 \|b\|^2_{D^{-1}}=b^\top D^{-1}b. \tag{3}
$$
All expectations are of quadratic forms under the recovered Gaussian. To see the parity sign, ordinary stationary reversal has drift $-b+2\,\mathrm{diag}(0,D)\nabla\log p$, by the density adjoint generator. Conjugate by $(x,v)\mapsto(x,-v)$. The reversed position drift is again $v$, and the reversed velocity drift is $-KY+\Gamma v-2D S^{-1}(v+MY)$, using the conditional Gaussian at $-v$. The path relative entropy rate is one quarter of the mean squared velocity drift difference in the $D^{-1}$ metric, by the drift-change formula for noise covariance $2D$. This applies on each finite interval by localization for linear drifts with finite second moments, or by applying the Gaussian exponential integrability test on sufficiently short intervals conditional on each starting state and concatenating. The finite initial marginal divergence contributes zero to the rate. This proves (3) without a Markov assumption on the observed sequence.

### Why timing matters even with all position tags

In dimension two take $J$ the quarter-turn matrix and fix $\omega\ne0$, $T>0$, $c>0$. For each $\gamma>0$ choose
$$
 C=cI,\quad M=\omega J,\quad S=TI,\quad
 D=\gamma TI,\quad \Gamma=\gamma I,\quad
 K=(T/c+\omega^2)I-\gamma\omega J,\quad m=0.
$$
These satisfy both covariance equations with $B=MC$, $A=S+MCM^\top$. The positive covariance solves the Lyapunov equation and velocity noise controls both position and velocity, so the drift is Hurwitz. Explicitly a left eigenvector with nonnegative real part would have zero velocity component by the Lyapunov equation, hence also zero position component by the drift structure. All crossing row intensities for every geometry are identical across this family. Yet (3) gives $2\gamma c\omega^2/T$, positive and arbitrarily close to zero. No strictly positive row-only bound is possible on those data. The same-plane slopes distinguish the family and restore equality.

The recovery uses ideal continuous-time frequencies. A finite duration bin substituted for the limit in (1) does not by itself certify a one-sided bound.

**Matrix check.** The [exact two-dimensional example](../check_recovery.py) takes $C=\left(\begin{smallmatrix}3&1\\1&2\end{smallmatrix}\right)$, $A=\left(\begin{smallmatrix}4&1\\1&3\end{smallmatrix}\right)$, $B_{12}=1=-B_{21}$ and $\Gamma=\left(\begin{smallmatrix}3&-1\\-1&2\end{smallmatrix}\right)$. The unsimplified covariance equations give nonsymmetric $K$ and positive definite $D$ not commuting with $\Gamma$. The script verifies the projection identity and inverts (2) by scalar elimination, recovering the initial matrices. Writing $V=MY+\varepsilon$ with independent covariance-$S$ residual in (3) gives $\Sigma=3485/4151$. This checks the matrix algebra separately from the crossing limit.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002563/)

[Official PC-002563](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/128.json) · [#7269](https://github.com/OpenRSI-Foundation/physics-commons/issues/7269) · [#10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/10879) · [#16764](https://github.com/OpenRSI-Foundation/physics-commons/issues/16764) · [Wong, ERL-M245, Eq. 36 and references](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1968/ERL-m-245.pdf) · [Da Costa and Pavliotis on reversal of stationary diffusions](https://arxiv.org/abs/2212.05125) · [Review of #10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/16919)

## Prior work on this problem

Titov #7269 uses ballistic tails on rings. Chen #10879 treats periodic systems and refining grids. Kuang #16764 uses the grazing first-return coefficient in planar radial traps. I use that short-time mechanism, historically related to Longuet-Higgins and Wong, in a simultaneous finite array of intersecting planes. The covariance reconstruction, matrix identification and fixed-law nonidentifiability example give a distinct finite-geometry result. The review in #16919 concerns #10879. No grid-limit assertion from that work is needed.
