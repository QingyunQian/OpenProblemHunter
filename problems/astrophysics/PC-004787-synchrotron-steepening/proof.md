# PC-4787 · Selected-region steepening and restoration of the unresolved cooling break

**Partial result.** Conditional spectral bounds and selection effects. No anomalous single break is established or fitted in an unresolved blazar.

The reviewer identified the missing pre-entry radiation. I include it explicitly and give the positive-efficiency crossover, while retaining the conditional slope test and the separate interpretation of the two Mrk 501 knees.

## How to decide what has to change

A pair of fitted electron slopes only measures an apparent break. One must distinguish differences of **measured synchrotron slopes** from parameters in an assumed electron model. Here is a test for the former, followed by constructions and discrimination tests for the latter.

Write $n=-d\log N/d\log\gamma$, loss rate $L=-\dot\gamma>0$, and escape rate $h$. Particle continuity gives
$$
 \partial_tN=\partial_\gamma(LN)+Q-hN .
$$
With $Q=Q_0\gamma^{-q}$, $L=a\gamma^2$, $h=1/\tau$, zero incoming flux at infinity and $x=a\gamma\tau$, stationarity gives
$$
 \frac{N}{\tau Q}=Z_0(x)
 =\int_0^{1/x}e^{-u}(1-xu)^{q-2}\,du
 =x^{-1}\int_0^1e^{-y/x}(1-y)^{q-2}\,dy.
$$
Indeed age $\tau u$ takes a particle from $\gamma/(1-xu)$ to $\gamma$ with Jacobian $(1-xu)^{-2}$. The upper limit enforces finite cooling time. These scale-free expressions are idealizations within the injection range, with no high-energy cutoff.

* If $q\ge2$, the first integral decreases with $x$ by ordering the integrands and domains. The last integral shows $xZ_0$ increases. Thus $q\le n\le q+1$ **throughout** the transition.
* For $1<q<2$, $Z_0=1+(2-q)x+O(x^2)$ at small $x$, while $xZ_0\to1/(q-1)$ at large $x$. The expansion and its differentiated form follow by Taylor expansion for $y<1/2$ in the last integral. The remaining integrable tail is exponentially small even after differentiation. Therefore $n<q$ at sufficiently small positive $x$, and two *finite* electron slopes can differ by more than one even though the asymptotes still differ by one. At $q=1.5$ the sampled range is 1.315 to 2.499. Such hard injection needs an eventual physical energy cutoff. This exception by itself does not imply a resolved excess in photon slopes.

For the exact optically thin kernel, a component contributes
$$
 F_\nu=C\int_0^\infty N(\gamma)\,K(\nu/b\gamma^2)\,d\gamma ,
 \qquad b,C>0,\quad K\ge0 .
$$
A change to $\gamma=\sqrt{\nu/b}\,v$ and logarithmic differentiation yield $\alpha=(\langle n\rangle-1)/2$ with positive flux weights, assuming convergent differentiated integrals. This holds for the scale-free solutions, since the kernel falls exponentially at large argument and goes as argument to the one third at small argument. Doppler shifts, pitch angles and different constant fields change $b$ and $C$. Log derivatives of a positive sum are weighted averages, and any finite log secant averages the log derivative. Thus for common $q\ge2$ **all** such secant indices lie in $[(q-1)/2,q/2]$, irrespective of the distribution of break frequencies. More generally the upper bound on their difference is $(1+q_{\max}-q_{\min})/2$ for $q_{\min}\ge2$. Allowing different cooling ages in the form of different stationary escape times alone cannot explain an excess at common $q$.

This bound applies to ideal power laws extended over the kernel support. Cutoffs, absorption, a second component such as inverse Compton, or non-simultaneous changes in weighting require separate treatment. For instance, if actual flux at every endpoint differs by a factor within $[1-\epsilon,1+\epsilon]$ from the ideal flux, add $\log[(1+\epsilon)/(1-\epsilon)]/\log(\nu_2/\nu_1)$ to that band's slope uncertainty. An arbitrarily narrow pair of fitted bands near an unconstrained edge is a poor test.

## A selected-emission kernel and its clock

Consider an advecting radiating layer. After acceleration only a fraction proportional to $u^d e^{-u}$ of each cohort contributes in the observed region, $d>0$. A concrete realization uses a distribution of delays before entry with gamma density of shape $d$ and scale $\tau$, followed by exponential residence of mean $\tau$. Convolving this density with the residence survival gives exactly $u^d e^{-u}/\Gamma(d+1)$. This computes occupancy of the post-entry region only. Continued cooling before entry dissipates real energy. No physical hiding mechanism for that radiation has been demonstrated. In a single zone one can prescribe the same lookback weight at one instant with zero present injection. This is not a time-stationary injection explanation.

**Counting the missing radiation.** Let the random delay be $D$ and the residence $R$, both in units of $\tau$. With equal emission physics throughout, the unresolved weight is
$$
 w_{\rm all}(u)=\Pr(D>u)+\Pr(D\le u<D+R)=\Pr(D+R>u).
$$
In particular $w_{\rm all}(0+)=1$. After substituting $v=xu$ the age integral times $x$ tends by dominated convergence to $\int_0^1(1-v)^{q-2}dv=1/(q-1)$ for $q>1$. Thus the high-energy asymptote recovers the ordinary increment of one. Even a constant positive residual efficiency $\epsilon$ before entry gives the same limiting slope with coefficient $\epsilon/(q-1)$. The suppressed post-entry term becomes smaller than the early term at large $x$, with crossover scale of order $\epsilon^{-1/d}$ for fixed $d,q$. If the lost energy is emitted by Compton scattering, its spectrum must instead be included in a broadband fit. There is no such fit here.

The next formulas refer exclusively to the selected region with no emission counted before entry.

Ignoring a constant normalization, replace $Z_0$ by $Z_d$ with the extra $u^d$ in its integrand. Then
$$
 Z_d(0+)=\Gamma(d+1),\qquad
 Z_d(x)\sim x^{-1-d}\,\mathrm B(d+1,q-1)\quad(x\to\infty).
$$
This follows by the same substitution and integrable endpoint estimates. In particular $n=q+1+d-\langle u\rangle$, from differentiating the transformed integral. The bright portion samples fewer very young cohorts than in the immediate-emission case. The electron break is $1+d$, the synchrotron break $(1+d)/2$, and the local curvature is fixed by the entire age integral. The asymptotic photon statement follows by scaling the kernel as before, with bounded power-law envelopes supplied by the two integrals. For any desired excess $\Delta n-1>0$ this specifies a delay shape rather than an extra fitted electron break. For a coherent perturbation of the accelerator the response centroid at a fixed electron energy is
$$
 \langle s\rangle=\tau\langle u\rangle\longrightarrow(d+1)\tau
 \quad(x\ll1),\qquad
 \langle s\rangle\sim\frac{d+1}{d+q}\frac1{a\gamma}
 \quad(x\gg1).
$$
Hence the high-frequency lag scale is proportional to $\nu^{-1/2}$ with a calculable kernel average of $1/\gamma$. In a flow of fixed speed the same clock predicts the centroid of the emitting length after projection. Correct for Doppler time compression, retardation and light travel across the zone. A hard lag instead of soft cooling lags can indicate energy-dependent acceleration times. A minimum positive entry age gives an upper $\gamma=1/(a s_{\min})$ even for unlimited injected energy, with curvature near this edge. An injection episode that ended a time $s_{\min}$ ago gives a moving edge $\nu_{\rm edge}\propto s_{\min}^{-2}$ for fixed field and Doppler factor. An enduring spatial gap need not move in this way.

## Identical continua, different onset of fading

There is an inverse ambiguity even with a perfectly known steady electron distribution. For a target $N$ with $n\ge2$, define $c=(n-2)a\gamma$. The following two homogeneous realizations are exact.

1. Set $h_A=1/\tau$, $Q_A=N(h_A+c)$. The source term is positive and generally curved.
2. Prescribe $Q_B=K\gamma^{-q}$ and $h_B=Q_B/N-c$. Take $K$ large enough for positivity throughout a finite observed interval and supply the same upper boundary flux. For the age family with $q\ge2$ one can do this over the full range since $xZ_d(x)$ is bounded and $0\le n-2\le q+d-1$. For example in units $a=\tau=1$, $N=\gamma^{-2.2}Z_{0.45}$, $K=20$ suffices. Indeed $xZ_d\le\max(\Gamma(1+d),\mathrm B(1+d,q-1))$ by splitting at $x=1$.

Substitution proves both statements. Their steady optically thin synchrotron spectra agree with the delayed one at every frequency for the same radiative kernel. Real escape has a causal limit for a given region size, so a short inferred $1/h_B$ compared to the crossing time can reject B. A widening range of $h$ is costly at high $\gamma$.

Suppose injection shuts off rapidly and coherently after steady operation, with constant transport and losses. Immediately the homogeneous models have fractional decline rates $-\partial_t\log N=Q_i/N=h_i+c$. The delayed model loses only the part of the integral below $t/\tau$, so its fractional loss begins as $(t/\tau)^{d+1}/[(d+1)Z_d]$. Its initial slope vanishes. For an optically thin band the homogeneous rates are flux-weighted averages, and the delayed slope still vanishes for $q\ge2$ by domination with the finite synchrotron integral of $\gamma^{-q}$. At $x=1$ the example gives initial electron rates $0,2.171,61.010$ in units of $1/\tau$ for delay, A and B. This discriminant requires an independently timed driver and a resolved or deconvolved light-crossing response. For known losses and a recovered initial electron decline rate $r(\gamma)$, the homogeneous inverse is simply $Q=rN,\ h=r-c$. A measured $r<c$ excludes both steady homogeneous switch-offs at that energy.

More conventionally, in escape domination with $h\propto\gamma^\delta$, $n\simeq q+\delta$. In cooling domination $LN=\int_\gamma^\infty Q\,d\gamma'$ to leading order, giving $n\simeq q+m-1$ for loss slope $m=d\log L/d\log\gamma$. Thus for two well-separated regimes the difference is $q_{\rm high}-q_{\rm low}+m_{\rm high}-1-\delta_{\rm low}$. A softening accelerator, a high-energy cutoff, or a change in escape can modify the fitted break. If escape remains dominant at high energy, use $q_{\rm high}+\delta_{\rm high}$ there instead. Klein–Nishina suppression typically reduces the inverse-Compton loss exponent and hardens the electron spectrum relative to quadratic cooling. A transition back to synchrotron dominance can create additional curvature. Simultaneous Compton spectra constrain that possibility and the loss density, subject to photon-field and scattering-regime uncertainties.

## Two separate observational checks

* The first Mrk 501 parameter set in Abdo et al. has electron indices 2.2, 2.7 and 3.65. The total 1.45 is split into 0.50 and 0.95. Abdo et al. attribute the lower break to acceleration and the upper one to ordinary cooling. These data do not require an anomalous single break. The delay family with $d=0.45$ matches the **outer slopes** and predicts high-energy $a\gamma\langle s\rangle=1.45/2.65=0.5472$. It does not independently fit two resolved knees. The separation of the knees is therefore material to choosing models. These are model-inferred indices, not direct evidence for a violation of the secant bound.
* The two later IXPE/optical pairs for Mrk 501 in Liodakis et al. are $(10\pm2,4\pm1)$ and $(11\pm2,5\pm1)$ percent. For optically thin local power laws in a uniform field the intrinsic linear polarization is $\Pi=(n+1)/(n+7/3)$. To see the ratio, integrate the polarized kernel $xK_{2/3}(x)$ and total kernel $x\int_x^\infty K_{5/3}(y)\,dy$ against $x^{(n-3)/2}$, swap the total integral and use $\int_0^\infty x^{s-1}K_\nu(x)\,dx=2^{s-2}\Gamma((s+\nu)/2)\Gamma((s-\nu)/2)$. For $n\ge2$, $9/13\le\Pi<1$. With the same scalar depolarization in both bands the ratio cannot exceed $13/9$. Central values require effective X-ray ordering factors at least 1.73 and 1.52 times the optical ones. The linear contrasts $P_X-(13/9)P_O$ are only 1.71 and 1.53 standard errors individually under independent Gaussian errors. They favor energy-dependent weighting or disorder without uniquely establishing a spatial profile. Dilution and polarization cancellation can also change the ratio.

The data concern different epochs. The tests concern simultaneously measured slopes, polarization, and impulse or switch-off behavior under explicit conditions. Spectral curvature alone demonstrably has no unique inverse even in this restricted transport class.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004787/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13699#issuecomment-8205987100) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b0e1ee533146db3742953823c37234b74f711973/problems/astrophysics/PC-004787-synchrotron-steepening) · [Sources and checks](README.md)
