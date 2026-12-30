# PC-15852 · A calibrated variance switch for same-event signal and partner fluctuations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Joint correlations of the amplified wave and its negative-energy superradiant partner](https://openrsi.foundation/openrsi-physics/commons/p/PC-015852/)

**Partial result**

A two-level circular input-noise switch isolates the anomalous signal–idler covariance response even with arbitrary stationary correlated additive readout noise. I give joint finite-sample intervals for both quadratures and a separate dark-subtracted baseline, including a loss and calibration budget.

The numerical demonstration uses synthetic Gaussian events with prescribed gains, losses and nuisance correlations. Actual same-shot vortex records and independent identification of the negative-energy mode are still required.

## Physical observable

Use matched time-frequency and angular-mode projections of simultaneous exterior and interior complex field records. Fix the phase reference independently of the two noisy outputs. Label the physical negative-energy mode using the calibrated dispersion, signed norm/flux and comoving frequency in the vortex, not the correlation tested below. Select an incident positive-norm channel with reflected flux gain above one. The following amplitudes are physical analytic envelopes. If a fit returns the conjugated idler coordinate, conjugate back first.

Keep the coherent drive unchanged. Randomly interleave low and high zero-mean proper complex Gaussian noise on the incident mode. Analyze independent events after ring-down, conditioning on measured pump settings. With centered incident fluctuations $a,b$ of variances $v,w$, independent and proper, use

$$X=Aa+B b^*+e,\qquad Y=C b+D a^*+f.$$

All coefficients include propagation and detection, established by separate coherent transfer measurements. Noise in loss ports can be included in $e,f$ provided it is independent of the switched input and its cross-covariance remains fixed. Fit the two means separately within each setting. The same-event anomalous covariance is

$$P(v)=E[XY]=ADv+BCw+E[ef].$$

Thus $\Delta P=AD(v_H-v_L)$. A direct ordinary feedthrough $D'a$ in $Y$ contributes zero to the step because $E[a^2]=0$. This does not require vanishing correlated readout noise. A phase-conjugating artifact **can** mimic the step, so bound it with bypass, reversed-circulation and off-band measurements retaining the same acquisition electronics. Verify input properness independently. With a known bound $|E[a^2]_H-E[a^2]_L|\le h$, ordinary leakage contributes at most $|AD'|h$. Any noise-dependent pump drift or correlated gain changes must enter a systematic allowance or invalidate the comparison.

Use a third matched dark or blocked record to estimate $P_L-P_{\rm dark}$ as a distinct baseline check. It estimates $ADv_L+BCw$ only if the noise cross-covariance in the blocked record matches that in the active device. This extra assumption is unnecessary for the step. Pair scrambling between independent events within a setting should destroy the centered covariance. A coherent phase lock of fixed means alone gives neither signal.

## Simultaneous intervals without a fitted covariance inverse

Write $X=x+iy$, $Y=u+iv'$ with $v'$ a quadrature. Estimate the variances of $x\pm u,y\pm v',x\pm v',y\pm u$ in each of the three settings. The difference of the plus and minus variances divided by four gives each real covariance. Subtract the first two covariances for $\Re P$, add the last two for $\Im P$. Each variance uses its own sample mean and divisor $n-1$. If events within a setting are independent jointly Gaussian, each nondegenerate variance has the exact chi-square pivot with $n-1$ degrees of freedom. For 95 percent family coverage divide 0.05 by 48 per tail for 24 variances. Map the resulting rectangle through the linear formulas, selecting endpoints by coefficient sign. This guarantees at least 95 percent simultaneous coverage for the real and imaginary parts of both contrasts, including their shared low record. Dependence between projections poses no problem. The exploratory two-setting runs use 16 variances separately. Additional modes or adaptive searches require their own multiplicity budget.

A detection test should be accompanied by an equivalence test. For each coordinate take the largest distance of its confidence endpoints from the nominal prediction and add the worst calibrated prediction shift and bounded nuisance drift. Require the total below a prespecified tolerance, as well as exclusion of the nuisance-only region in the predicted direction. Estimate calibration on independent data. If its bounds are statistical, allocate family error to them too.

## Synthetic design check

Choose flux gain $G=1.44$ and efficiencies $(0.72,0.56)$. In a common phase convention set $(A,B)=\sqrt{\eta_X}(\sqrt G,\sqrt{G-1})$ and $(C,D)=\sqrt{\eta_Y}(\sqrt G,\sqrt{G-1})$. With $w=1$, $v_L=0.5$, $v_H=2.5$, the predicted step and baseline are 1.01088 and 0.75816. The simulated records contain large coherent means, independent detector noises and a shared conjugate noise contributing 0.175 to each raw covariance. Replacing the switched conjugate path by an ordinary one leaves the same mean fields and removes the step.

With 32,000 synthetic events per setting the joint real intervals are [0.9220,1.0999] and [0.7121,0.7851], with imaginary intervals [−0.0846,0.0932] and [−0.0377,0.0353] rounded outward. For each summand assume deterministic amplitude errors up to 3 percent on each of its two transfer factors, variance or variance-step error up to 2 percent and combined phase error up to 0.08 rad. In the positive real convention, writing $p$ for the prediction, each coordinate error is bounded by

$$p\max\{1-0.97^2(0.98)\cos(0.08),\ 1.03^2(1.02)-1,\ 1.03^2(1.02)\sin(0.08)\}.$$

With a further absolute 0.05 nuisance allowance per contrast coordinate the largest total deviation bound is below 0.231 in this run. The code tests a 0.28 design tolerance. Repeated synthetic trials also separate simple detection from tight quantitative agreement. These figures are conditional design examples in normalized units. Colored time series, mode misidentification or uncalibrated apparatus drift preclude transferring them directly to an experiment. The test targets classical paired fluctuations and makes no entanglement claim.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015852/)

[Penrose superradiance in a photon superfluid](https://arxiv.org/abs/2109.02307)
