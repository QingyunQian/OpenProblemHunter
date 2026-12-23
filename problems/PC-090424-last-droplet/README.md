# The last-droplet law exists for every finite p > 1

**Theorem.** In [PC-90424](https://github.com/OpenRSI-Foundation/physics-commons/issues/3472), on the common exponential-spacing coupling, $`T_N/S_N`$ converges almost surely and in every finite positive moment to a finite variable of unbounded support. In particular the answer to the marginal question is yes.

The starting point is [Zhang and Cui, §§3–7 and 13](https://github.com/DelicateNorman/last-droplet-time/blob/9e0a0ab46f2a582db55fb817ccba7101ea6cbb84/proof.md). The new steps are a decreasing memory kernel at the power-law entrance, a bounded-past uniqueness lemma, and a first-exit argument. They avoid assuming a global slow clock or a contraction in the sup norm. Only limits of the finite samples need be identified.

## 1. Scaling and available compactness

Fix a realization of the proposers' coupling on the probability-one event of the strong law. With $`B_i`$ the partial sums of independent unit exponentials, take $`V_i(0)=1-(B_i/B_{N+1})^{1/p}`$ in decreasing order. These have the correct ordered law by uniform spacings. Put

$$
P_i=B_i^{1/p}-B_1^{1/p},\quad \gamma=p/(p+1),\quad \eta=1-\gamma,\quad e^{g_0}=1/(S_N B_{N+1}^{1/p}).
$$

Then $`P_i\sim i^{1/p}`$ and $`S_N/N\to1/(p+1)`$. In unit-total volumes the largest volume $X$ and absolute gaps $`Y_i`$ satisfy, in the proposers' clock,

$$
Y_i'=Y_i h(Y_i/X),\quad Y_i(g_0)=e^{g_0}P_i,\quad \sum_i(X-Y_i)_+=1,\qquad h(d)=3/[1+(1-d)^{1/3}+(1-d)^{2/3}]
$$

for $0\le d\le1$, continued by 3 above one. Here and below positive cube roots are used on this interval. The largest particle has gap zero. Continue dead gaps and include the labels beyond $N$ as inactive. With $`d_i=Y_i/X`$,

$$
k=(\log X)'=\mathrm{average}_{d_i<1}\,3[1-(1-d_i)^{1/3}],\qquad d\tau/dg=3X-X'.
$$

These follow by subtracting the two volume equations and differentiating the constraint. Death is outward since $`k<3`$.

Use the bounds and extraction of §§5–7 of the linked proof. We recall why they apply. On $`g_0\le g\le0`$ the quantity $`C(g)=e^{-\gamma g}X(g)`$ stays between positive constants independent of $N$. For the lower bound take the maximum of $1/n$ and $`e^g P_n`$ at active count $n$. For the upper bound, $`h(d)-1\le C_h d`$ gives

$$
1/(e^{-g}Y_i)\ge 1/P_i-O(e^{\eta g}).
$$

Thus all $`P_i`$ below a small multiple of $e^{-\eta g}$ contribute at least $X/2$ apiece. These bounds and $0\le k\le3$ give local compactness of $X$ and, by the gap equation, each fixed gap. Only finitely many labels can be active on a compact clock interval since $`Y_i\ge e^g P_i`$. Every subsequential history has the same bounds on the negative half-line and $`e^{-g}Y_i\to P_i`$ at minus infinity. Call these histories sample limits.

## 2. A second compactness argument on the many-particle scale

Look at clocks $g=a+t$ with $a\to-\infty$ and $`a-g_0\to\infty`$, or at shifts of sample limits with $a\to-\infty$. At time $t$ use the current label $`z=e^{\eta(a+t)}P_i`$ and gap $`y=e^{-\gamma(a+t)}Y_i`$. The label measures with weight $`e^{\gamma(a+t)}`$ per atom converge on bounded intervals to $`d\mu(z)=p z^{p-1}dz`$, by $`P_i\sim i^{1/p}`$. Along characteristics $z'=\eta z$. After extraction, $`C(a+t)`$ converges locally uniformly to a continuous driver $`C(t)`$, using the same letter for a limit. The limiting equations are

$$
\frac{d}{dt}\log y=h(y/C)-\gamma,\quad y/z\to1\text{ along each ray at }-\infty,\quad \int(C-y)_+\,d\mu=1. \tag{1}
$$

Here are details ensuring passage through extinction. Only bounded current labels matter since $y\ge z$. For small $z$ we have $`1\le y/z\le1+O(z)`$ uniformly by the reciprocal estimate. Moreover $k$ stays below $3-b$ for some $`b>0`$ in this regime. Indeed a fixed small interval of labels has $`d_i\le1/2`$ and forms a positive fraction of all active labels, by the upper bound on the active cutoff and the label counts. Hence near $d=1$, $`(\log d)'=h(d)-k\ge b/2`$ a.e., also in limits. For a given driver the small-label estimate and the scalar equation uniquely determine the gap. At the remote end the log difference of two solutions has growth coefficient $`O(z)`$, integrable in past time. Ordinary uniqueness applies below the threshold, and the strict crossing gives the continued exponential after it. Bounded derivatives on compact intervals and this uniqueness imply convergence along **any** convergent sequence of positive current labels, by extracting the corresponding characteristics backwards on compact intervals. The zero label follows by the small-label estimate. Ratios of larger to smaller gaps are at least the label ratios by monotonicity of $h$, so there is only one threshold label. This proves (1) by weak convergence, and also convergence of the active averages for $k$ at each fixed time, since the threshold has zero limiting mass. The same arguments hold on a past half-line including its right endpoint.

There is a unique constant driver $`C_*`$ in (1). For constant $C$ write $`d=y/C=D(z/C)`$, determined by

$$
\eta vD'(v)=D(v)(h(D(v))-\gamma),\qquad D(v)\sim v\quad(v\downarrow0).
$$

Separation of variables gives a strictly increasing solution reaching 1 at a finite $`v_*`$ since $h-\gamma\ge\eta$, with the stated normalization fixing the scale. The mass is $`C^{p+1}\int(1-D(v))_+d\mu(v)`$, fixing $`C_*`$. Write $`R=C_*v_*`$.

## 3. The continuous start approaches this driver

For fixed elapsed clock $`u=g-g_0`$, finite $`C(g_0+u)`$ converge uniformly on compact $u$ intervals to the continuum trajectory $`C_0(u)`$ from the given initial volume law. To check this use [Niethammer–Pego, Theorems 1.1–1.2](https://arxiv.org/pdf/math/9808010) in original volume and time units. The initial decreasing quantiles converge uniformly to $1-s^{1/p}$ by the strong law, hence the evolving ranked volumes, including the top $L$, converge uniformly on compact physical intervals. The elapsed clock is

$$
3u=\log(L(t)/L(0))+\int_0^t L(s)^{-1}\,ds,
$$

by the top equation. It is strictly increasing and unbounded in the continuum (either $L$ is bounded or its logarithm diverges). Thus inverses converge on compacts. The factor $`e^{-\gamma g_0}/S_N`$ tends to $`(p+1)^\eta`$. This proves the assertion and transfers the two-sided bounds to $`C_0`$ for all $u\ge0$.

In the continuum the initial beta function is constant $\gamma$ by the conditional residual mean $`(1-x)/(p+1)`$. By [Conlon–Dabkowski, Theorem 1.1](https://arxiv.org/pdf/1810.09196) the living volume normalized by its living mean converges weakly to the subcritical similarity law. This also gives convergence of the normalized upper endpoint here. Indeed, if the living fraction is $`s_0`$, the relative gap at rank $`s\le s_0`$ is at most $`(s/s_0)^{1/p}`$ by gap-ratio monotonicity and the initial quantile. One may take ranks approaching $`s_0`$ from below. Thus top divided by living mean is bounded by $p+1$, and at least a fraction $\epsilon^p$ is within relative distance $\epsilon$ of the top. Every subsequential endpoint is consequently the upper endpoint of the same weak limit. It follows that $`k=3(1-\mathbb E[(V/L)^{1/3}])`$ converges. Since $`\log C_0`$ is bounded and has derivative $k-\gamma$, the limit is $\gamma$.

Therefore each translated limit of $`C_0`$ at $u\to\infty$ is constant. Each satisfies (1), by approximating the translated intervals $`[-j,0]`$ by finite samples with $`g_0+u\to-\infty`$ using compact-time convergence (take a subsequence with $`u\ge2j`$). Hence $`C_0(u)\to C_*`$. This step uses fixed-time continuity only. It gives no direct approximation on the last-particle time scale.

## 4. Linearized history comparison

We give the compactness statement needed twice below. Compare two solutions on $t\le0$, either both of (1), or both shifted sample limits with the same labels and shift $`a_j\to-\infty`$. In both cases suppose their drivers tend to $`C_*`$ uniformly on the whole past. Denote them by $`C_1,C_2`$ with the sequence index suppressed. Suppose $`b_j>0`$ bounds the past sup norm of the log difference and put

$$
f_j(t)=(\log C_1(t)-\log C_2(t))/b_j.
$$

Then on every compact past interval

$$
f_j(t)+\int_0^\infty K(u) f_j(t-u)\,du=o(1) \tag{2}
$$

uniformly, for a single nonnegative kernel independent of the sequence.

For the derivation follow each common positive label ending at $z$ at time $t$. Set $`G(d)=dh'(d)`$ below one, zero above. The two log ratios $`\log(y_i/C_i)`$ give a secant slope $`A(s)`$ of $`w\mapsto h(e^w)`$, defined by the segment average of $`G(e^w)`$, with immaterial values at an isolated crossing. The log gap difference divided by $`b_j`$ solves $`l'=A(l-f_j)`$ with zero incoming value. Hence

$$
l(t)=-\int_0^\infty H_{j,t,z}(u) f_j(t-u)\,du,\quad
H_{j,t,z}(u)=A(t-u)\exp\left(\int_{t-u}^t A(s)\,ds\right).
$$

The incoming term vanishes for each fixed comparison by the identical incoming normalization and integrability of $A$.

For clarity, the following bounds justify the secant formula and its limiting use even for labels dying at the observation time.

* On bounded current label ranges the histories converge on each bounded lookback to the constant-driver characteristics, uniformly for compact observation times. This follows from the subsequence argument of §2, also for (1), where the same reciprocal estimate follows by integration from minus infinity. In both cases $k\to\gamma$ uniformly on compact intervals by convergence of active averages along any converging sequence of observation times. For (1) the formula for $k$ follows by differentiating the mass along rays, whose measure scales by $e^{\gamma t}$. At the stationary solution $k=\gamma$.
* At long lookback $u$, $`A(t-u)=O(e^{-\eta u})`$ uniformly by the small-label estimate. On any remaining compact lookback interval both log ratios have derivative at least $\eta/2$ a.e. for large $j$, as does each convex combination. The time integral of $G$ along each combination in the strip $-\delta\le w\le0$ is $`O_p(\delta^{1/3})`$ since $`G(e^w)=O(|w|^{-2/3})`$. Thus truncation of that strip and of the infinite tail gives convergence in $`L^1(du)`$ of $`A(t-u)`$ and then of $`H_{j,t,z}`$ whenever $z$ converges. This includes the endpoint $R$, and at zero label the limiting kernel is zero. In particular these norms are uniformly bounded.
* The limiting kernel for label $z$ is

$$
H_z(u)=G(d_z(u))\exp\!\left(\int_0^u G(d_z(v))\,dv\right),\qquad d_z(u)=D(ze^{-\eta u}/C_*).
$$

The same estimates give continuity in $z$ with values in $L^1$. The convergence just proved is uniform on compact label and observation ranges by subsequence compactness.

Subtract the mass constraints at time $t$. The positive-part secant multiplier $`\theta(z)`$ lies in $`[0,1]`$, equals 1 when both labels are strictly active and 0 when both are inactive. Writing $\mathcal L$ for the logarithmic mean, one obtains exactly

$$
f_j(t)\int\theta\,\mathcal L(C_1,C_2)\,d\mu_j
=\int\theta\,\mathcal L(y_1,y_2)\,l(t)\,d\mu_j
$$

with zero gap term for the top and $`\mu_j`$ the common current label measure. Both constraints use the same measure. All relevant labels are bounded, the multipliers converge off the single threshold, and the mass of a shrinking neighborhood of the threshold tends to zero. The denominator tends to $`C_*R^p`$. Substituting the formula for $l$ gives (2) with

$$
K(u)=R^{-p}\int_0^R d_z(0)H_z(u)\,d\mu(z). \tag{3}
$$

Indeed the integrated kernels converge in $L^1$ before pairing with any $`f_j`$ bounded by one. Approximate the continuous $`L^1`$-valued limiting integrand by a finite partition in $z$ and use weak convergence on its intervals. All convergence holds along arbitrary converging observation times, giving the asserted uniform error.

## 5. Why arbitrarily large kernel mass is harmless

The kernel is positive and strictly decreasing with finite first moment. In fact put $`D_0=d\,\partial_d`$. The positive power series for $h-1$ gives

$$
(D_0G)(h-1)\ge G^2,\qquad D_0G\ge G
$$

by Cauchy–Schwarz on the coefficients, or variance of the series index. For $`0<z<R`$ the negative logarithmic derivative of $`H_z`$ in lookback is

$$
\frac{D_0G}{G}(h-\gamma)-G\ \ge\ \eta .
$$

At zero lookback (3) is finite since $D'$ is positive and finite at the threshold and the singularity has exponent $2/3$. Consequently $`K(u)\le K(0)e^{-\eta u}`$ and $K$ is continuous by domination. Its decreasing Stieltjes measure $\nu=-dK$ charges every open subinterval.

**Bounded-past lemma.** The only bounded continuous $f$ on $`(-\infty,0]`$ satisfying $`f+K*f=0`$ there is zero, where convolution uses past values. Integrate the equation between any two times. Replacing each shifted integration interval by the original costs at most $`2u\|f\|_\infty`$, so every integral of $f$ is bounded by $`2\|f\|_\infty\int uK(u)du/(1+\int K)`$. Thus a primitive $F$ is bounded. Adjust its additive constant so $`F+K*F=0`$, possible by differentiation. Integration by parts gives

$$
F'(t)=\int_0^\infty [F(t-u)-F(t)]\,d\nu(u).
$$

Translate times approaching the past supremum of $F$ to zero and take a locally uniform subsequential limit on the past by bounded Lipschitz continuity. The limit satisfies both equations (use the integrated derivative equation, then continuity). At its right endpoint the left derivative is nonnegative, whereas the integral is nonpositive. Full support forces this whole limiting past to be constant, necessarily zero by the primitive equation. Thus the supremum is zero. Apply the same argument to $-F$.

In (2) the convolutions of bounded functions are uniformly equicontinuous by translation continuity of the zero-extended kernel in $L^1$ (extend inputs by zero into the future). The uniform local residual tending to zero therefore gives local uniform subsequential convergence, and each limit solves the exact equation by integrability. **In particular $`f_j(0)\to0`$.**

## 6. First exit, uniqueness and completion

First there is a radius $`\delta_0>0`$ in which no continuum past (1) remains within log distance $`\delta\le\delta_0`$ of $`C_*`$ and attains that positive distance at zero. Otherwise compare such a sequence with the stationary solution using $`b_j=\delta_j\downarrow0`$ in (2), contradicting $`|f_j(0)|=1`$.

It follows that for **every** sequence of finite-system clock times with $a\to-\infty$ and $`a-g_0\to\infty`$, $`C(a)\to C_*`$. Otherwise choose a fixed $\delta$ in the preceding range strictly below a subsequential discrepancy. By §3 choose a fixed elapsed time $U$ after which the continuum start stays within $\delta/2$. For the finite systems take the first exit to log distance $\delta$ after $U$ and before or at $a$. Its elapsed time diverges by compact-time convergence, and its absolute clock tends to minus infinity. Centering there and applying §2 produces the forbidden continuum past. In consequence every sample limit satisfies $`C(g)\to C_*`$ at minus infinity by a diagonal finite approximation.

Finally compare any two sample limits. If their drivers differ arbitrarily early, take $`t_j\to-\infty`$ and let $`b_j`$ be the positive supremum of their absolute log difference on $`g\le t_j`$. Center at a time $`a_j\le t_j`$ where at least $`b_j/2`$ is attained. The discrete version of (2) forces the normalized difference at zero to tend to zero, a contradiction. Thus the drivers agree on an early half-line. Uniqueness along each ray gives identical gaps there, and only finitely many still active labels need be evolved forward, uniquely up to and through each death by §3 of the proposers' proof.

Every subsequential sample limit is therefore identical. Since the second gap grows strictly through one at a finite clock $`g_*`$, the finite completion clocks converge to it. Integrating the clock identity and using the integrable early bound gives

$$
\tau_N\ \longrightarrow\ 3\int_{-\infty}^{g_*}X(g)\,dg-1.
$$

The bound $`\tau_N\ge\frac14\log(P_3/P_2)`$ on the last two-particle interval and the common all-moments upper bound in §6 of Zhang and Cui apply to this coupling. The lower bound has unbounded support as the second exponential can approach zero independently of the first and third. This proves nonconstancy and moment convergence.

## Reproduction

The proof is analytic. Run **python3 -IB check.py** for exact rational diagnostic checks of the kernel derivative, including large $p$, and the power series identities. No numerical integration or fitted convergence rate enters the proof.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
