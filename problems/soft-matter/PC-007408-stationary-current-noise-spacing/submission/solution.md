# PC-7408 · Finite-volume mixing and a length-uniform spread of resolved peak spacings under conserved white currents

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can conserved noise select a wavelength of nonreciprocal Cahn–Hilliard waves?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007408/)

**Partial result**

At fixed noise strengths any two initial wave trains with the same means converge in total variation to the same law at each finite period. As the period grows the pooled resolved spacings are uniformly integrable. With arbitrarily high probability every prescribed finite set of admissible gaps occurs with positive densities bounded below independently of the period. This rules out concentration at a single spacing, including after fixed prominence filtering.

The problem does not specify noise covariance or a peak detector. I chose independent additive white currents and a fixed smooth sampling rule, and take long time before large volume. Positive lower probabilities can be small. This does not identify a universal limiting wavelength or address vanishing noise.

## Statement and conventions

For independent additive white currents of any fixed positive strengths, I prove loss of the initial wave train at **each fixed length**, and a length-uniform result for spacing measured at fixed spatial resolution. The spacing distribution stays tight and retains positive mass at every fixed admissible spacing. This permits a preferred mean with substantial or very small satellite probabilities. There is no assertion that the mean has a unique thermodynamic limit.

Use the one-dimensional Brauns–Marchetti equations on the periodic interval of length $L$, with $A=-\partial_x^2$,
$$
\begin{aligned}
du&=-A(\kappa A u+a u+u^3+bv)\,dt+\sigma_1\partial_x dW_1,\\
dv&=-A(cu+dv)\,dt+\sigma_2\partial_x dW_2 .
\end{aligned}\tag{1}
$$
Here $d$ inside the parentheses denotes the positive diffusivity, $\kappa>0$, $bc<0$, and $a$ may be negative. The noises are independent cylindrical Brownian motions in spatial $L^2$, with $\sigma_i>0$. Both spatial means are fixed, the same for all initial data being compared. These assumptions include the deterministic coefficients used by Chen [#8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392). They specify a noise law because conservation by itself does not do so.

Take $L=nh$, $h>0$ fixed and $n\ge 3$. Fix a smooth nonnegative kernel $\psi$ of integral one supported in $(-h/4,h/4)$. At stationarity call $j$ a peak if $U_j=\langle u,\psi(\cdot-jh)\rangle$ strictly exceeds $U_{j-1}$ and $U_{j+1}$, with cyclic indices. Let $N$ be the peak count and $N_k$ the number of peaks whose next peak is $k$ grid steps away, wrapping once for a single peak. Use the pooled spacing law
$$
\mathcal P_L(kh)=\mathbb E N_k/\mathbb E N.
$$
This weights each observed peak equally in a stationary ensemble. For every fixed $k\ge2$ there is $p_k>0$ independent of sufficiently large $n$ such that
$$
\mathcal P_L(kh)\ge p_k,\qquad
2h\le\sum_k kh\,\mathcal P_L(kh)=L/\mathbb E N\le h/p_2. \tag{2}
$$
These conclusions hold with the long-time limit taken before increasing $L$. In particular all subsequential spacing laws have a persistent spread. The theorem concerns resolved peaks of the demixing concentration. It does not assert a statement for a spectral maximum or a particular algorithm for merging nearby droplets.

## 1. Construction and uniform local moments

Write $\bar u,\bar v$ for the means, $r=-b/c>0$, and for mean-zero pairs put
$$
\|(w,z)\|_*^2=\|A^{-1/2}w\|_2^2+r\|A^{-1/2}z\|_2^2 .
$$
Use the corresponding affine $H^{-1}\times H^{-1}$ space for (1). All integrals in space are unnormalized. Constants in uniform estimates may depend on the coefficients and means, with $L\ge1$.

Subtract a stationary mean-zero Gaussian pair $(X,Y)$ driven by the same currents, obtained by replacing $au+u^3$ by $X$ in the linearized first equation and retaining the couplings. In an orthonormal real Fourier mode of frequency $q\ne0$ the drift matrix is $-q^2$ times
$$
\begin{pmatrix}1+\kappa q^2&b\\c&d\end{pmatrix}.
$$
Its weighted symmetric part is strictly dissipative after the negative factor. Stationary second-moment balance cancels the cross term,
$$
(1+\kappa q^2)\mathbb E X_q^2+rd\,\mathbb E Y_q^2=(\sigma_1^2+r\sigma_2^2)/2 .
$$
Thus $\sup_{L\ge1,x}\mathbb E |X(x)|^4<\infty$ by summing $L^{-1}(1+\kappa q^2)^{-1}$ and Gaussianity. The pair is continuous in time in the negative norm at each fixed $L$. Indeed a mode's mean squared increment over $t\le1$ is bounded by $C\min(1,t(1+q^4))$ by the linear solution, uniform boundedness in the weighted norm of the deterministic semigroup and the mode noise variance $O(t q^2)$. Summing with $q^{-2}$ gives $O_L(t^{1/4})$, and higher Gaussian moments give continuity. The second concentration need not be a pointwise field. No nonlinear function of it is used.

Put $w=u-\bar u-X$, $z=v-\bar v-Y$. The remaining equations are deterministic for fixed noise, with potentials $\kappa A w+aw+bz+(a-1)X+(\bar u+X+w)^3$ and $cw+dz$, ignoring constants. Testing against the inverse Laplacian in the weighted pair gives
$$
\frac{d}{dt}\|(w,z)\|_*^2+
c_0(\|\partial_x w\|_2^2+\|w\|_4^4+\|z\|_2^2)
\le C(L+\|X\|_4^4). \tag{3}
$$
Here $c_0>0$. The cross terms cancel, and Young's inequality absorbs the lower powers using $w(w+\xi)^3\ge c_1 w^4-C|\xi|^4$.

For precision, project the equations for the remainder onto nonzero modes through a cutoff, leaving $X$ fixed in the cubic. Estimate (3) gives finite-time bounds in $L^\infty H^{-1}$ for both components, $L^2 H^1\cap L^4(dt\,dx)$ for $w$ and $L^2 L^2$ for $z$. The equations bound their time derivatives in $L^{4/3} H^{-4}$, by duality against smooth tests in one space dimension. Compactness in $L^2 L^2$ for $w$ and $L^2 H^{-1}$ for $z$ follows from the time-derivative compactness lemma, or by truncating modes then using equicontinuity of each finite set of coefficients. Almost-everywhere convergence of $w$ along a subsequence and the uniform $L^{4/3}$ bound identify the weak cubic limit. The energy test passes to the limit by spatial heat smoothing applied to the weak equations. In detail, the smoothed tests converge in $L^2 H^1\cap L^4$ and $L^2 L^2$ respectively, so every integrated term converges by Hölder. Weak continuity follows from the mode equations and the uniform negative norm bound. At each endpoint the heat smoothing converges in that norm, giving the energy identity and then strong continuity.

For two solutions with the same noise the difference $(w',z')$ satisfies
$$
\frac d{dt}\|(w',z')\|_*^2\le C\|(w',z')\|_*^2. \tag{4}
$$
Use monotonicity of the cubic, cancellation of the cross terms and $\|w'\|_2^2\le\|A^{-1/2}w'\|_2\|\partial_x w'\|_2$. This proves uniqueness, convergence of the mode construction without a subsequence in the compactness topology, and the Feller property. The construction is adapted by convergence from adapted approximations. The auxiliary stationary Gaussian initial condition can be removed since the same difference argument makes the solution independent of its choice. Equivalently for two stationary starts of the linear part driven by the same future, their difference solves the homogeneous linear equations. The linear energy estimate gives the same $L^2 H^1$ and $L^2 L^2$ regularities, and the first component is in $L^4(dt\,dx)$ almost surely by the two Gaussian bounds. Hence the difference test remains legitimate. Independence of future increments and uniqueness give the Markov property.

Time-averaging (3) at fixed $L$ gives tightness in the negative norm by compact embedding from $L^2$ and tightness of the fixed Gaussian law. The Feller averaging argument yields an invariant probability $\pi_L$. By lower semicontinuity and the fourth moment of $X$ it satisfies
$$
\mathbb E_{\pi_L}\int_0^L |u|^4\,dx\le CL. \tag{5}
$$
The possibly length-dependent initial negative norm contribution vanishes because the averaging time goes to infinity first.

## 2. Forgetting initial data

For fixed $T>0$ couple two solutions from arbitrary initial states of the same means, using the same noise. Add to the second solution a drift equal to minus its difference from the first divided by $T-t$. The construction above applies up to any time short of $T$ since the additional linear terms are bounded there. If $D(t)$ denotes their squared distance in the negative norm, (4) gives
$$
D(t)\le D(0)e^{Ct}(1-t/T)^2 .
$$
Thus the second solution extends continuously to the first at $T$. A mean-zero forcing $f$ in one component can be generated by changing the corresponding current by the spatial primitive of $f/\sigma_i$, of squared $L^2$ norm $\|A^{-1/2} f\|_2^2/\sigma_i^2$. Consequently the integrated squared shift for this adapted control is at most $C_T D(0)$ deterministically. Girsanov's theorem applies by Novikov's condition. Under the equivalent changed probability the controlled solution has the ordinary transition law from its own start, first before $T$ and then at $T$ by continuity. Since the endpoints agree under the original law, the two ordinary transition probabilities at $T$ are equivalent.

The state space is Polish, the process stochastically continuous, and this regularity holds at every positive time. Doob's theorem (apply it to the time-one skeleton, then use total variation contraction for the remaining time) in the form of [Kulik and Scheutzow](https://page.math.tu-berlin.de/~scheutzow/RLM-2015-026-001-07.pdf) now gives uniqueness of $\pi_L$ and convergence in total variation from every initial state, hence from every smooth wave train. By translation covariance this unique law is translation invariant. Equation (5) therefore bounds the expected fourth-power integral over each fixed spatial window by a constant times its length, independent of $L$.

At stationarity ties between neighboring readings have probability zero. Their difference is a real continuous semimartingale by testing (1) with the smooth difference of two kernels. Its finite-variation drift is time integrable by the bounds above, and its martingale part has strictly positive constant quadratic variation rate, $\sigma_1^2$ times the squared norm of the spatial derivative of the kernel difference. The semimartingale occupation formula gives zero time at equality, and stationarity transfers this to each fixed time. Thus a maximum is a peak and every cyclic list of spacings sums to $L$ almost surely.

## 3. A local forcing estimate independent of box length

Finite-volume regularity by itself gives no control of rare patterns as $L$ grows. I next show that any prescribed strict ordering of the readings at a fixed finite run of grid sites has stationary probability bounded away from zero uniformly in large $L$.

For a run with $m$ sites, (5), translation invariance and Jensen give a constant $M$ such that the ordinary stationary readings all have magnitude at most $M$ with probability at least $3/4$. Choose a smooth compactly supported profile $g$ of zero integral whose readings on those sites have the desired ordering with consecutive ranked values separated by more than $2M+3$. Use smooth bumps constant on each kernel support, adding a compensating bump outside those supports. All can be placed in a fixed window $I$ independent of the torus length. Thus $\|A^{-1/2}g\|_2$ is bounded independently of $L$, by using the compactly supported primitive on the line and subtracting its mean on the torus.

Start at stationarity and during $0\le t\le\epsilon\le1$ add a deterministic forcing $g/\epsilon$ in the $u$ equation, keeping the same Brownian motions for the ordinary and forced solutions. Denote the latter by $(\tilde u,\tilde v)$ and put
$$
G=tg/\epsilon,\qquad w=\tilde u-u-G,\qquad z=\tilde v-v .
$$
After subtracting the ramp, no factor $1/\epsilon$ remains in the difference equation. Test as in (3). Split the cubic difference into
$$
[(u+G+w)^3-(u+G)^3]+[(u+G)^3-u^3].
$$
The first part is nonnegative when paired with $w$. The second has squared $L^2$ norm bounded by $C_g\int_I (1+|u|^4)$. Bound its pairing by Young's inequality, absorbing the resulting $\|w\|_2^2$ by interpolation as in (4). The remaining linear terms involving $G$ are bounded by pairing $\kappa A G+aG$ with $w$ and $cG$ with $rz$, using part of the dissipation of $z$. Hence
$$
\frac d{dt}\|(w,z)\|_*^2\le C\|(w,z)\|_*^2+C_g\int_I(1+|u|^4).
$$
The initial difference is zero. Taking expectations and using (5) locally gives $\mathbb E\|(w,z)(\epsilon)\|_*^2\le C_{g,I}\epsilon$ uniformly in $L$. Each reading of $w$ is bounded in magnitude by $\|\psi'\|_2\|A^{-1/2}w\|_2$. Choose a fixed $\epsilon$ small enough that all errors are below one with probability at least $3/4$. By intersection the forced readings have the specified ordering with probability at least $1/2$.

The deterministic current shift has squared Cameron–Martin norm
$$
J=\|A^{-1/2}g\|_2^2/(\sigma_1^2\epsilon)
$$
bounded independently of $L$. Its density relative to the unshifted driving law has second moment $\exp(J)$. By Cauchy–Schwarz the ordinary stationary probability of the ordering is at least $\exp(-J)/4$. This argument need not shift the rough random field through the cubic by an exact change of measure. Only the smooth imposed current is shifted.

## 4. Consequences for spacing

For $k\ge2$ choose a strict ordering on positions $-1,0,\ldots,k,k+1$ with a peak at 0, a trough at 1, a strictly increasing sequence from 1 to $k$ and a decrease at $k+1$. There are no peaks strictly between 0 and $k$. By §3 this has probability at least $p_k>0$ for all sufficiently long domains. Translation invariance gives $\mathbb E N_k\ge n p_k$ and $\mathbb E N\le n$, proving the probability bound in (2). Since adjacent peaks are impossible and the spacings sum to $L$, the mean is between $2h$ and $h/p_2$ as asserted. Tightness follows by Markov's inequality. Every subsequential limit has positive mass at each fixed $kh$, for example at both $2h$ and $3h$. At fixed $L$, convergence of the pooled statistics follows from total variation convergence of the snapshot law because the counts are bounded by $n$.

## 5. Typical samples and prominent peaks

There is a stronger conclusion for individual snapshots. Fix an integer $r_0\ge1$ and any finite prominence cutoff $\Delta\ge0$. Require a peak to exceed **every** other reading within $r_0$ grid steps by more than $\Delta$. Write $N,N_k$ for these counts here, with empty snapshots contributing zero counts. For every $k\ge r_0+1$ and every $\eta>0$ there exist $b_{k,\eta}>0$ and $n_0$ such that
$
\Pr_{\pi_L}\{N_k\ge b_{k,\eta} n\}\ge1-\eta\qquad(n\ge n_0). \tag{6}
$
This holds simultaneously for any fixed finite set of spacings by reducing the failure probabilities, and implies the corresponding frequency bound for $N_k/N$ on this event. The guaranteed density may be very small.

On sites $-r_0$ through $k+r_0$ make 0 and $k$ the two largest readings, with a strict increase from 1 to $k$ and all rank differences exceeding $\Delta$. These two peaks are accepted with no intermediate peak. In §3, replace both error probabilities $1/4$ by $\delta/2$ for arbitrary small $\delta>0$ and increase the spacing of the profile ranks beyond $2M+3+\Delta$. By the same moment and small-time bounds the shift forces the specified gap with probability at least $1-\delta$.

Place $m$ translates of this test in disjoint windows including the supports of the primitives. Use compactly supported primitives without subtracting their spatial means, leaving the forcing unchanged and the squared current cost bounded by some $J_0$. On the original initial-state and driving-noise space let $Z_i$ be the density of the **individual** shift for test $i$. These variables are independent with mean one and second moments at most $e^{J_0}$ because their stochastic integrals have disjoint supports. The success events $A_i$ in the ordinary snapshot at $\epsilon$ can be highly correlated. We only need $\mathbb E Z_i{\bf1}_{A_i^c}\le\delta$.

The probability that the average of the $Z_i$ is less than $3/4$ is at most $16e^{J_0}/m$. The average of $Z_i{\bf1}_{A_i^c}$ exceeds $1/4$ with probability at most $4\delta$, and the average of $Z_i^2$ exceeds $B$ with probability at most $e^{J_0}/B$. Outside these exceptions Cauchy–Schwarz gives
$
\frac1m\sum_i{\bf1}_{A_i}\ge \frac{1}{4B}.
$
Choose $\delta$ small first, then $B$ large, then take $m$ large enough. At fixed parameters a positive fraction of $n$ disjoint windows fits, and every success contributes a distinct starting peak. This proves (6).

Packing in **any** interval of $l$ sites proves that the probability $a_l$ of finding no peaks there goes to zero uniformly for $n\ge 2l$ as $l$ grows. All the moment and shift estimates are local and the number of tests tends to infinity. In each gap longer than $2l$ steps at least half the sites have the next $l$ sites peak-free. Thus by translation invariance
$
\sum_{k>2l} k\,\mathbb E N_k\le 2n a_l .
$
For $n<2l$ the sum is empty. By (6) the denominator $\mathbb E N$ is at least a fixed positive multiple of $n$ for large $n$. Thus the pooled gaps are uniformly integrable. At positive thresholds the event $N=0$ is allowed at finite length. Its probability tends to zero, and the pooled mean is $L\Pr(N>0)/\mathbb E N$. For the original rule this is exactly (2).

These bounds prove the persistent-spread alternative for resolved peak spacings, even after a fixed finite prominence cutoff. They exclude both concentration at one spacing and escape of a nonvanishing part of the first moment to long gaps. A preferred scale could coexist with small but persistent tails.

Chen's numerical observations concern particular finite runs, filtering and noise levels. Here the order of limits and length-uniform estimates are rigorous for a specified detector, but the lower probabilities may be very small. The argument does not predict the measured peak spacing in those runs, exclude a common limiting mean, or cover vanishing noise or resolution.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007408/)

[Brauns and Marchetti](https://arxiv.org/abs/2306.08868), model and discussion of wavelength selection. [Chen #8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392) reports numerical evidence for loss of initial dependence and finite peak-count spacing. The present argument addresses the continuum stochastic dynamics for a specified detector. [Kulik and Scheutzow, A coupling approach to Doob's theorem](https://page.math.tu-berlin.de/~scheutzow/RLM-2015-026-001-07.pdf) for convergence from equivalence of transitions. [Debussche and Zambotti](https://arxiv.org/abs/math/0601313) for background on the different scalar reflected conservative equation.

## Prior work on this problem

[Yixiong Chen #8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392) reports finite-time simulation results. The present continuum argument proves mixing and controls rare gaps and the frequency of different spacings as length tends to infinity.
