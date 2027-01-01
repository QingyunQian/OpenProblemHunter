# PC-1269 · A joint recurrence, depth and phase law for deep Chandler minima under continual excitation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Stochastic and climate-driven contributions to rare Chandler wobble minima](https://openrsi.foundation/openrsi-physics/commons/p/PC-001269/)

**Partial result**

For a smooth stationary proper Gaussian envelope I derive the joint limiting law of minimum depth, phase reversal and residence time per deep passage. With exponential strong mixing, the count has a Poisson limit. Half of sufficiently deep entries reach at least 120 degrees of phase change in the limit, without any restart of the excitation. Spectral broadening and an overall power increase can shift the absolute-threshold entry rate in opposite directions.

The phase here is measured between inward and outward crossings in the rotating frame. No observational fit or quantitative attribution to current climate change is claimed. The asymptotic count result requires well-separated events on the mixing scale.

## A joint recurrence and phase test

Model the Chandler component after removal of the annual motion and secular drift. Write the complex pole displacement as $e^{i\omega_C t}Z(t)$. The test uses the slowly varying envelope $Z$ as a plane vector. Fix an absolute amplitude threshold $r$. Count **entries** into the open disk of radius $r$, recording time to the next exit, minimum amplitude in that passage, and the smaller unsigned angle between the two envelope vectors at entry and exit. This definition needs no phase estimate at zero. A filtered record and the predicted process must use the same filter. Large phase changes measured between remote epochs are a different statistic.

Here is an explicit stochastic null hypothesis. In the rotating frame take
$$
 \dot Z+\gamma Z=F,\qquad \gamma>0.
$$
$F$ is the effective complex excitation. Start in the stationary regime and take a zero-mean proper complex Gaussian excitation with a smooth spectrum giving $C^2$ envelope paths and finite derivative variances through order two. Assume a continuous spectral density positive on a frequency interval. For the Poisson assertion also assume strong mixing of the envelope with exponentially decreasing coefficient. None of these assumptions is inferred from the two historical events.

Use the convention $\mathbb E Z(t)\overline{Z(0)}=\int e^{i\xi t}S_Z(\xi)d\xi$ and define
$$
 M_j=\int \xi^j\frac{S_F(\xi)}{\gamma^2+\xi^2}d\xi,\quad
 \sigma^2=M_0/2,\qquad \tau^2=(M_2-M_1^2/M_0)/2 .
$$
The two components have variance $\sigma^2$. Conditional on $Z=z$, velocity $V=\dot Z$ has mean $i(M_1/M_0)z$ and covariance $\tau^2 I$ by Gaussian regression. The frequency shift thus drops out of the normal velocity.

**Predictions.** The mean number of entries per unit time is exactly
$$
 \nu_r=\frac{r\tau}{\sigma^2\sqrt{2\pi}}\exp[-r^2/(2\sigma^2)]. \tag{1}
$$
As $r\downarrow0$, on a time interval of length $t/\nu_r$ the count tends to a Poisson law of mean $t$. At a typical entry (sampled by count, not time spent in the disk), write $D$ for duration, $m$ for minimum radius and $\Theta$ for the angle. Jointly,
$$
 (m/r,\ D/r,\ \Theta)\ \Rightarrow\
 \left(U,\frac{2\sqrt{1-U^2}}{S},2\arccos U\right),              \tag{2}
$$
where $U$ is uniform on $[0,1]$ and independent of $S$ with density
$\sqrt{2/\pi}\,s^2\tau^{-3}\exp[-s^2/(2\tau^2)]$ for $s>0$. In particular $\Pr(\Theta\ge\theta)\to\cos(\theta/2)$ for $0\le\theta\le\pi$. Half the deep entries have at least a $120^\circ$ angle in the limit. An almost complete reversal is favored by a small impact parameter. Even without a change of excitation law, the limiting probability of at least two episodes on this time scale is $1-e^{-t}(1+t)$.


## Flux and marks

The first Rice formula for inward crossings is
$$
 r\int_0^{2\pi}p_Z(rn)\ \mathbb E[(-n\cdot V)_+\mid Z=rn]\,d\phi ,
 \qquad n=(\cos\phi,\sin\phi).
$$
It gives (1) directly. For precision about weighting, the same formula inserts a bounded continuous functional of the translated path inside the expectation to count marked entries. One derivation is to approximate the level density by a thin radial shell times the inward normal speed. For a fixed positive radius there are almost surely no tangencies on a compact time interval. Indeed on a bound for the second derivative of $|Z|^2$, a tangent hit forces a mesh value within $O(\Delta^2)$ of $r^2$, which has probability $O(\Delta)$ after the union bound by bounded density. Exhaust the derivative bounds. The shell integrals converge pathwise, and Fatou gives the upper bound for nonnegative weights. For the reverse inequality count mesh intervals going from outside to inside. The unweighted count is bounded by the integrable true count just obtained. Its expected limit per unit time equals the flux integral. Condition on $Z(0)=(r+\Delta w)n$ for $w>0$ and let the mesh step $\Delta$ decrease. The conditional increment divided by $\Delta$ tends to $V$ conditioned on $rn$. Its covariance stays bounded and its conditional mean is $O(r+\Delta w)$. Thus the entry probability has a uniform integrable Gaussian tail in $w$, and integrating the limiting event $w<-n\cdot V$ gives the formula. This proves equality for unit weight and therefore for continuous bounded weights by complementing. It identifies the law on compact path intervals, hence also for measurable marks by measure uniqueness.

In the small-radius entry law, the limiting joint measure of $n,V$ is proportional to
$$
 (-n\cdot V)_+\,d\phi\,p_{V\mid Z=0}(V)dV .
$$
For fixed velocity the angular integral is twice its speed. This size bias turns the Rayleigh speed into the density of $S$ above. If $\alpha$ is the signed deviation of $n$ from the direction opposite to $V$, its density is $\cos\alpha/2$ on $(-\pi/2,\pi/2)$. Hence $|\sin\alpha|$ is uniform. On bounded rescaled time intervals $Z(rt)/r$ converges to $n+tV$ in the entry law in $C^1$. Indeed conditional Gaussian paths can be coupled by subtracting the regression on $(Z(0),V(0))$ and restoring the prescribed values. The residual has zero position and derivative at zero. The crossing weights have uniformly integrable velocity tails, so Taylor expansion on compact velocity sets suffices. The limiting chord has nonzero speed and transverse endpoints almost surely. Its exit, closest approach and angle are continuous under this convergence, by restricting first to transverse chords exiting before a fixed large time, then exhausting these chords. This proves (2).


## Why entries do not count the same rare dip repeatedly

For intervals of length $H$ and their entry count $N$,
$$
 \mathbb E[N(N-1)]\le C H^2r^2 \qquad(0<r\le1).                 \tag{3}
$$
Use two inward fluxes at lag $h$ with position arguments $a=rn$ and $b=rn'$ in the joint density. This gives an upper bound by the shell and Fatou argument on pairs of times separated by more than any fixed positive cutoff. The joint position law away from zero lag is nonsingular by the spectral assumption, uniformly so for lags bounded away from zero by covariance decay. Regression moments there are uniformly bounded, so the product of the two surface elements supplies $r^2$.

For small $h>0$ set $w=(b-a)/h$. The law of $(Z(0),(Z(h)-Z(0))/h)$ has covariance tending to the positive definite covariance of $(Z,V)$. Thus the joint position density is at most $Ch^{-2}e^{-c|w|^2}$. At the two times write the velocities as $w+R_j$. Before conditioning, the differences from the random secant velocity have mean-square norm $O(h^2)$ by the second derivative bound. Conditional on $a,w$, their Gaussian means are $O(h(1+|w|))$ by Cauchy–Schwarz and bounded inverse covariance of the position-secant pair. Conditional variances are $O(h^2)$.

Crucially $-n\cdot w=n'\cdot w=A\ge0$. The product of inward speeds is bounded by
$$
 (A+|R_0|)(|R_1|-A)_+\le (|R_1|+|R_0|)|R_1| .
$$
Its conditional expectation is at most $Ch^2(1+|w|^2)$. This cancels the possible density singularity uniformly. Removing the lag cutoff proves (3).

In fixed nondimensional units use blocks of length $r^{-1/2}$ separated by gaps of length $\log^2(1/r)$. Discard the gaps and the incomplete end block, whose total expected count is $o(1)$ on the stated time scale. By (3) the summed probability and summed expected number of entries in blocks with two or more are $O(\sqrt r)$. For the occupied-block indicators the joint probability generating function on $[0,1]$ differs from the product by at most a constant times the number of blocks times the mixing coefficient of the gap, by successive factorization of bounded variables. This vanishes. The independent product tends to the Poisson generating function since the individual occupancy probabilities vanish and sum to $t$.

The assumptions are nonempty. Take a proper complex white noise convolved with a nonzero real smooth compactly supported causal kernel $g$ for the envelope. The effective excitation uses kernel $g'+\gamma g$. This model has finite memory and no change of parameters. The null does not require a deterministic interruption or restart.


## A climate contrast and its limitations

For two sustained excitation regimes, compare (1) at a *common* depth in pole-displacement units. In a fixed stable response write $G=S_F/(\gamma^2+\xi^2)$ and $\bar\xi=M_1/M_0$. To first order a change $\delta G$ gives
$$
 \delta\log\nu_r=
 \frac{\int (\xi-\bar\xi)^2\delta G\,d\xi}{2\int(\xi-\bar\xi)^2G\,d\xi}
 +\left(\frac{r^2}{2\sigma^2}-1\right)
 \frac{\int\delta G\,d\xi}{\int G\,d\xi}.
$$
This follows by differentiating the centered spectral moment, whose centering derivative vanishes. At fixed power, broadening increases the entry rate. Multiplying the whole spectrum by a common factor decreases the rate to first order for $r<\sigma$ when that factor increases. A threshold set as a fraction of the regime's own RMS would remove this latter effect exactly. Even the sign of the change cannot be deduced from more excitation power alone.

One can estimate the two moments from independently reconstructed excitation after applying the same transfer and band filter as used on the pole, then test counts and the joint marks on withheld windows. The angle law and its depth relation alone are weak evidence for a restart mechanism. A dip whose residence time is large compared with $r/\tau$ tests a different prediction. For finite radii and given spectra the path-weighted flux formula gives the mark distribution without the small-radius approximation. The Poisson approximation requires rare entries relative to the mixing time and counts **all** inward crossings under the stated rule. Sparse sampling, multi-year smoothing and a selection rule imposing long duration change the test. For a slowly changing or deterministic mean use the time-dependent flux with the actual bivariate position density and conditional velocities, not (1). No fit of $\sigma,\tau$ to the two events is made here. The calculation does not establish that this null fits either record or that actual recent climatic forcing changes either spectral moment.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001269/)

[Continual excitation and phase variations](https://www.sciencedirect.com/science/article/abs/pii/S026437071100130X), [Jeon et al. on the 2011 mass anomalies](https://ira.lib.polyu.edu.hk/bitstream/10397/116919/1/Jeon_Diminished_Chandler_Wobble.pdf) and [modern-record analysis](https://arxiv.org/abs/2605.29056) for the motivation. [Rice formulas for random waves](https://arxiv.org/pdf/1102.0389) for crossing-method background. The particular crossing bounds used here are derived in the text.

## Prior work on this problem

Earlier work treated continued excitation, discrete mass anomalies and possible interruptions of the wobble. The single-crossing flux is a standard Rice statistic. I combine it with a small-radius joint mark law, an explicit bound against double counting on short lags and a spectral response test.
