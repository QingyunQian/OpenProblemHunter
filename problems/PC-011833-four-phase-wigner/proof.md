# Four bounded homodyne statistics for mechanical Wigner negativity

This is a proposed test with explicit acceptance conditions. No experimental observation is claimed. Use one trapped center-of-mass mode, $[X,P]=i$, vacuum variances $1/2$, time measured in radians of the harmonic motion. Randomize the setting after preparation, use independent fresh preparations, keep every accepted preparation regardless of readout, and fix the test in advance.

## Witness

For $t=\sqrt5$ average the function

$$
 (1+\cos(tX))(1+\cos(tP))
$$

against the initial Wigner distribution. Use the ordinary phase-space product, **not** a product of noncommuting observables. With $C_\theta(k)=\mathrm{Re}\langle e^{ik(X\cos\theta+P\sin\theta)}\rangle$ the value is

$$
 B=1+C_0(t)+C_{\pi/2}(t)+
 [C_{\pi/4}(\sqrt2t)+C_{-\pi/4}(\sqrt2t)]/2 .
$$

This follows from the Weyl characteristic function and cosine addition. Every positive phase-space law has $B\ge0$, including every bimodal law whatever the relative peak heights, positions or widths. A negative value witnesses negativity without identifying any particular pixel.

## Finite-window detector

After state preparation switch to a calibrated harmonic analysis trap. At each chosen phase collect the phase homodyne signal of a linear position probe for duration $d$ centered on the desired time, adding a full period if necessary, or using the equivalent angle modulo $\pi$ for the real cosine. In units of calibrated displacement use the shot-noise model

$$
 dX=P\,du,\quad dP=-X\,du+\sqrt{S/d}\,dW_b,\qquad
 dY=X\,du+\sqrt{d/(4\eta S)}\,dW_m .
$$

Here $S$ is the integrated free momentum-kick variance from **all** probe recoil, $\eta$ includes the fraction of displacement information collected, transmission, mode overlap and receiver efficiency. The amplitude and phase vacuum noises have independent unit symmetrized Wiener covariances. Equivalently the linear quantum input-output model has measurement operator $\sqrt{S/d}\,X$, momentum diffusion $S/d$ and homodyne gain $2\sqrt{\eta S/d}$. For a single linear output mode one needs only its Weyl characteristic function. Linear propagation expresses its exponent as a system quadrature plus independent-field linear quadratures in the input vacuum. Their Gaussian factor gives the same formula even for a signed initial Wigner distribution.

Set $a=\sin(d/2)/(d/2)$. Use the integrated output divided by $ad$ with independent Gaussian electronic noise of referred variance $V_e$. The deterministic part is exactly the center quadrature. A momentum kick at $u\in[0,d]$ contributes with kernel $(1-\cos(d-u))/(ad)$. Thus the characteristic function is attenuated by $D_k=\exp(-k^2 V/2)$ with

$$
 V=\frac{1}{4\eta S a^2}
 +\frac{S}{a^2d^3}\int_0^d(1-\cos u)^2du+V_e+V_r .
$$

$V_r$ includes independent Gaussian noise accumulated in the preliminary rotation and any additional calibrated linear noise referred to this readout. For instance momentum diffusion $D_p$ per radian before the pulse over length $l$ contributes $D_p\int_0^l\sin^2(l+d/2-u)\,du$. The probe term is bounded by $Sd^2/(20a^2)$. Simply ignoring recoil or using its entire final momentum variance as position imprecision would both be incorrect. Use the calibrated attenuation separately for each frequency and angle.

## Operating point and calibration contract

Take $d=0.10$ (about 1.59 percent of a period), $S=60$, $\eta\ge0.15$, $V_e+V_r\le0.01$. One illustrative allocation is $0.25$ information collection, $0.8$ transmission including overlap, $0.8$ detector efficiency. Then $V<0.068$ and $D_k>0.70$ at both frequencies. The [24 percent efficiency reported for a levitated sphere](https://arxiv.org/abs/2103.03853) gives a scale for efficiency only. The pulse strength, dynamic range and technical budget must be demonstrated separately. Use a compensated linear probe with flat temporal gain, balancing mean radiation pressure and calibrating the optical spring under the pulse. For a 100 kHz mode the pulse lasts about 159 ns. The large final recoil is acceptable because the measurement is destructive. Recoil during preparation belongs to the unknown input state.

Require independent calibration certifying, simultaneously at the four settings,

$$
 |\mathbb E\cos(kY_{\rm norm})-D_k C_\theta(k)|\le0.004
$$

with failure probability at most 0.005. Here $D_k$ is the nominal calibrated number at least 0.70. This is a detector assumption requiring controls, **not** a condition to infer by assuming a Fock input. The following is one sufficient error budget.

* A variance error of at most $0.0003$ costs at most $0.0015$ by differentiation. For additional non-Gaussian noise use its measured characteristic function instead, with the same absolute transfer budget. Bound impulse response, gain and rotation errors using calibration kicks and independent amplitude bounds.
* For a classical anharmonic readout, if the extra dimensionless acceleration is bounded in absolute value by $b$ for duration $L$ through the pulse, variation of constants bounds the displacement error by $bL/a$. For a cubic residual $-\kappa X^3$ use $b=|\kappa|R^3$ inside $|X|\le R$. The same integral applies with the actual stochastic force path. Require this error plus all other displacement errors to be at most $0.0005$ except on runs of probability at most $0.0004$. For example with $L\le 2\pi+0.1$, $R=10$ and $|\kappa|\le 3\times10^{-8}$ the cubic contribution is below $0.0002$. Include the full trajectory escape probability, including recoil, without discarding runs. The cost is at most $\sqrt{10}(0.0005)+2(0.0004)$ in the measured cosine. Together the errors are below $0.004$.
* For quantum certification one needs a bound on the response of the quantum input-output channel too. A sufficient alternative for the nonvariance budget is an integrated dilation error $\int\|\Delta H(u)\psi_{\rm ideal}(u)\|du\le0.0012$ in dimensionless units for the prepared ensemble including probe fields and purifying systems. Duhamel and contractivity then cost at most $0.0024$ in a bounded cosine. For a residual quartic potential the integrand is $|\kappa|\sqrt{\langle X^8\rangle_{\rm ideal}}/4$, so independently bounded moments suffice. In a finite-band apparatus this comparison can be made before the white-noise limit. Unmodeled nonlinear evolution, saturation and phase-correlated preparation must be excluded or charged to these budgets.

The original trap can be anharmonic during preparation. Only the analysis channel needs the stated control. Arbitrarily unknown nonlinear analysis maps could fake incompatible quadrature marginals and are outside the guarantee.

## Decision and power

Draw the four settings with probabilities $(1/3,1/3,1/6,1/6)$. For each shot form $Z=3\cos(kY_{\rm norm})/D_k$, so $|Z|\le3/0.70$ and $|1+\mathbb E Z-B|\le3(0.004)/0.70$. At $N=200000$ reject positivity only if

$$
 1+\overline Z+3(0.004)/0.70+
 (3/0.70)\sqrt{2\log(200)/N}<0 .
$$

One-sided Hoeffding and the calibration union bound give false certification probability at most 0.01. Thresholds refer to a fixed sample count. Do not repeatedly test until success.

For planning, take the initial mixture $0.97|1\rangle\langle1|+0.03|0\rangle\langle0|$. Its cosine is $(1-0.97 k^2/2)e^{-k^2/4}$ by normal ordering. The witness is below $-0.13$. Twice the sum of statistical and systematic allowances is below $0.10$, so even with worst allowed bias a second one-sided Hoeffding bound gives at least 99 percent detection probability including calibration failure. The mixture model is used only for power.
