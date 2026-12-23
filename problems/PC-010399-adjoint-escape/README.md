# PC-10399 | A jump-generator prefactor and a saddle reduction by adjoint escape

Use **completed passage**, from the prescribed site $a$ to the target neighbourhood $B$, not killing at first contact with the separatrix. See [the question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10399), [clarification #3497](https://github.com/OpenRSI-Foundation/physics-commons/issues/3497), [the posing review](https://arxiv.org/abs/2307.12406) and [Landim and Seo](https://arxiv.org/abs/1605.01009) for nonreversible walks built from cycles in a potential.

We give a relative-error generator formula, then prove its reduction to a local saddle factor times a **global stationary amplitude ratio** under explicit conditions. The latter theorem allows arbitrary stationary currents subject to the stated checks. It does not assume that the limiting drift determines the invariant law. The geometric hypotheses of the question alone do not imply the regular stationary asymptotics used in the reduction.

## 1. A positive finite-generator prescription

Write $Q$ for the actual generator at volume $V$, with row sums zero. First suppose the chain is finite and irreducible. Compute any positive invariant weights $w$ (e.g. the directed in-tree sums with edge weights $`Q_{ij}`$), and use the reverse rates $`Q^*_{ij}=w_j Q_{ji}/w_i`$ off diagonal. Define $`u_i`$ to be the probability under $`Q^*`$ to hit $a$ before $B$, including time zero. For any function $f$ equal to 0 at $a$ and 1 on $B$,

$$
 \kappa=\frac{C}{Z},\qquad
 Z=\sum_i w_i u_i,\qquad
 C=\sum_i w_i u_i (Qf)_i
   =\sum_{i\notin B,j\in B}w_i u_i Q_{ij}. \tag{1}
$$

Indeed $w u$ as a row vector times $Q$ vanishes outside $a,B$ and has total influx $C$ into $B$. Its value at $a$ is $-C$. Dividing by $C$ therefore gives the occupation measure before killing, by the killed linear equations. The last expression is positive and uses no cancellation.

For example the following uses only finite path products and gives a leading prefactor even for irregular volume dependence. Set $`u_a=1,u_B=0`$ and use lower and upper initial values 0 and 1 elsewhere. Repeatedly replace interior values by their averages under the embedded reverse jump chain, keeping the boundary fixed. These are monotone brackets for $u$ and converge because the finite chain hits the boundary almost surely. Insert the brackets in the positive expressions for $C,Z$. Stop when $`C_- >0`$ and $`C_+ Z_+ \le (1+1/V) C_- Z_-`$. Then

$$
 K_V=e^{V\Delta I} C_-/Z_+,\qquad
 \kappa=K_V e^{-V\Delta I}(1+\theta_V),\quad 0\le\theta_V\le 1/V.
$$

All factors use the original jumps. There is no efficiency claim for this general prescription. Subexponentiality follows when the stipulated logarithmic law holds. For an unbounded nonexplosive chain the positive time integral of survival up to exit from increasing finite boxes converges by monotone convergence to the mean in question. Finite-box truncation has no uniform relative error without tail information.

## 2. A saddle theorem avoiding the global committor solve

Here are sufficient conditions, chosen so the nonlocal checks involve weights and paths, not unknown hitting probabilities. Use a bounded domain of the $1/V$ grid in dimension $d$, with full lattice near an interior minimum $`a_0`$ and saddle $s$, a fixed finite set of jump increments $r/V$, rates $`O(V)`$, and $a$ a nearest mesh point to $`a_0`$. Assume the following.

1. Up to common normalization $`w(x)=(A(x)+o(1))e^{-VI(x)}`$ uniformly, $A$ positive continuous, $I$ smooth, with unique minimum on the closure of the region outside the target at $`a_0`$, Hessian $`H_a>0`$. At $s$ the gradient vanishes and $`H=I''(s)`$ has one negative and all other eigenvalues positive. Write $`\Delta I=I(s)-I(a_0)>0`$.
2. Near $s$, both forward and reverse rates divided by $V$ are smooth limiting functions plus uniform $`O(1/V)`$ errors (two bounded derivatives for the limits suffice). Both drifts vanish there, with linearizations $`J,J_*`$ and common infinitesimal covariance $`D=\sum_r r r^T q_r(s)>0`$ in fluctuation coordinates, where $`q_r`$ are forward rate limits. Require

$$
 J_*=-J-DH,\qquad HJ+J^TH+HDH=0 .
$$

These are local tests. For a smooth weight expansion with relative corrections smooth to first order they follow by reversing the rates and expanding $`\sum q_r(x)(e^{r\cdot\nabla I(x)}-1)=0`$ at the saddle. Assume $J$ has one simple positive eigenvalue $\lambda$ and the others have negative real parts.
3. Let $Jv=\lambda v$, $l=Hv$, and orient $v$ so that $`t=l^T(x-s)`$ is negative at $`a_0`$ and strictly positive on the target with a fixed margin. The plane $t=0$ has its unique minimum of $I$ at $s$, with a positive gap outside each neighbourhood. The reverse unstable right eigenvector $`v_*`$ normalized by $`l^Tv_*=1`$ has descending cones to the two sides, in the precise path sense below.
4. For each grid point in a fixed small ball about $`a_0`$ there is a path to $a$ with polynomially many edges of symmetrized conductance $`(w_iQ_{ij}+w_jQ_{ji})/2`$ at least $`V^{-p}e^{-V I(s)+cV}`$. For grid points with

$$
 R\le\sqrt V |t|\le R+1,\qquad
 |x-s-v_* t|\le\epsilon |t|,\qquad R=\log V,
$$

require paths with the same polynomial length bound and conductance at least $`V^{-p}e^{-VI(s)+cR^2}`$ to $a$ on the negative side and $B$ on the positive side. Here $`c,\epsilon>0`$ and $p$ are fixed. These conditions can be checked, for instance, by downhill mesh paths.

Then

$$
 \boxed{\displaystyle
 \kappa=(1+o(1))\,\frac{\lambda}{2\pi}
 \sqrt{\frac{\det H_a}{|\det H|}}\,
 \frac{A(s)}{A(a_0)}\,e^{-V\Delta I}.} \tag{2}
$$

In particular the amplitude can be read from the ratio $`w(s_V)/w(a)`$ at nearest mesh points after stripping off the barrier. This step retains order-one corrections invisible to the limiting drift.

### Boundary values from the cut

Take $`f=1_{\{t>0\}}`$ in (1). The bound $0\le u\le1$ and the plane assumption imply $`C\le V^{O(1)}e^{-VI(s)}`$ by summing absolute crossing fluxes. The energy $`\langle u,-Q^*u\rangle_w=C`$ is exactly the sum over unordered edges of symmetrized conductance times squared voltage drop. By Cauchy–Schwarz along each path, the squared endpoint difference is at most $C$ times the sum of inverse conductances on the path. Hence $`u=1+o(1)`$ throughout the well ball and $u$ tends uniformly to its respective boundary value in the two specified exit cones. Ordinary lattice Laplace summation now gives

$$
 Z\sim V^{d/2}(2\pi)^{d/2} A(a_0)e^{-VI(a_0)}/\sqrt{\det H_a}.
$$

### Reverse splitting at the saddle

The identities imply $`J_*=H^{-1}J^TH`$, $`l^TJ_*=\lambda l^T`$ and $l^TDl=2\lambda b$ with $`b=-l^TH^{-1}l>0`$. For $`y=\sqrt V(x-s)`$ in compact sets we claim

$$
 u(x)=\Phi(-l^Ty/\sqrt b)+o(1), \tag{3}
$$

where $\Phi$ is the standard normal CDF. Here are details for the growing exit scale. In reverse time, stop the fluctuation process $Y$ at $`|l^TY|\ge R`$, at $`|(1-v_*l^T)Y|\ge\epsilon R`$, or at $T=2\log R/\lambda$. Up to stopping the drift is $`J_*Y+O((1+R^2)/\sqrt V)`$, and the martingale part has jumps $`O(1/\sqrt V)`$ and bracket rate $`D+O((1+R)/\sqrt V)`$. The stable component stays below its threshold with probability tending to one. Indeed the stable matrix exponential and its derivative are integrable on the half-line, so integration by parts bounds the noise convolution by a constant times the maximal martingale norm, which is $`O_P(\sqrt T)`$ by Doob. The drift error is negligible.

For the unstable component, multiply by $e^{-\lambda t'}$ at elapsed time $t'$. The stopped value equals its initial value plus the exponentially weighted martingale and $`o(1)`$. On any fixed time interval stopping has vanishing probability by the same moment bounds with bounded propagator there. The martingale central limit theorem applies on that interval by convergence of the bracket and vanishing jumps. The tail after time $K$ has second moment $`O(e^{-2\lambda K})`$ uniformly. The stopped scaled coordinate therefore tends to a normal variable of mean $l^Ty$ and variance $b$. Failure to exit by $T$ would put it within $1/R$ of zero, a vanishing-probability event. The sign at exit consequently has the claimed splitting probability, and bounded jumps give overshoot $`o(1)`$. Apply the strong Markov property and the path bounds. This argument works along any converging sequence of initial $y$, giving uniformity on compacts.

### Flux integral

Use $`f(x)=F(\sqrt V t)`$ in (1), with $F$ smooth, zero below $-1$, one above $1$. In fluctuation coordinates its generator tends to $`(l^TJy)F'(z)+\lambda b F''(z)`$ with $z=l^Ty$. The integrand is supported in a bounded normal slab. The plane assumption and the positive restriction of $H$ to $\ker l^T$ give Gaussian domination in tangential directions there (the generator is bounded by $`C(1+|y|)`$ locally). Away from the saddle the contribution is exponentially smaller. After removing $`V^{d/2}A(s)e^{-VI(s)}`$, the remaining integral has weight $`e^{-y^THy/2}\Phi(-z/\sqrt b)`$ by (3).

On each plane of fixed $z$, completing the square gives center $`H^{-1}lz/(-b)`$ and density in $dz$ equal to
$`(2\pi)^{(d-1)/2}e^{z^2/(2b)}/\sqrt{b|\det H|}`$.
The linear term $l^TJy$ thus averages to $\lambda z$. Finally

$$
 \int\Phi(-z/\sqrt b)e^{z^2/(2b)}
       (zF'(z)+bF''(z))\,dz=\sqrt{b/(2\pi)}
$$

by integration by parts. Dividing by $Z$ proves (2).

## 3. A coupled driven example

In the reflecting grid rectangle $`[-2,2]\times[-1,1]`$ take

$$
 I=U(x)+y^2/2,\quad U=(x^2-1)^2,\quad
 w=e^{-VI+\eta x}.
$$

Start at $`(-1,0)`$ and take $B=\{x\ge3/4\}$ in the rectangle, a fixed neighbourhood of $`(1,0)`$. For each nearest pair use rate $`V\sqrt{w_j/w_i}`$ from $i$ to $j$, multiplied on horizontal bonds by $2+y/2$. At each vertical triple $`(i,j,k)`$ in increasing height add a directed circulation $i\to j\to k\to i$ of stationary flow

$$
 V(2+x/2)(w_i w_j w_k)^{1/3},
$$

i.e. divide by the origin weight for each added rate. There is a directed length-two return jump. The chain is nonreversible, and its horizontal speed depends on the hidden vertical coordinate. The invariant weights are exact by flow balance.

For either orientation of the cycles, with $p=y$, the limiting vertical drift contributed by the cycles is $`(2+x/2)(e^{-p}+1-2e^p)`$ forward and $`(2+x/2)(2e^{-p}-1-e^p)`$ backward. Both restore toward zero. Nearest-neighbour drifts are $`-2(2+y/2)\sinh(U'/2)`$ and $`-2\sinh(y/2)`$. Thus the saddle is at the origin, $\lambda=8$, $`H=\operatorname{diag}(-4,1)`$, $`H_a=\operatorname{diag}(8,1)`$, and the reverse unstable axis is horizontal. At the saddle $`D=\operatorname{diag}(4,14)`$ and $`J=J_*=\operatorname{diag}(8,-7)`$. First decreasing $`|y|`$ and then moving horizontally toward the nearer well gives the required paths, since $I$ is already below $1-cR^2/V$ in sufficiently narrow cones. The stationary potential barrier also equals the minimum action. Indeed the jump Hamiltonian at $\nabla I$ is zero by balance, giving the action lower bound by convex duality, and the reversed downhill orbit run backwards on $y=0$ attains it in the infinite-time limit (the maximizing velocity is $`\partial_p\mathcal H(x,\nabla I)=-b_*(x)`$, with $`b_*`$ the reverse drift). Endpoints can be joined at arbitrarily small cost since the nearest rates are positive there.

Consequently the completed rate is asymptotic to

$$
 \frac{4\sqrt2}{\pi}e^\eta e^{-V}.
$$

Even a bounded oscillating sequence $`\eta_V`$ is allowed with the same relative error by compactness. All such choices have the same limiting jump Hamiltonian. A constant prefactor from the limiting rates alone would miss this dependence.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
