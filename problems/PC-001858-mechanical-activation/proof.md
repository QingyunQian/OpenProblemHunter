# A pulse regime with a single activation scale

This is a conditional result for a hypothetical pulse and local instability model. It depends even on the dimension of the accepted stress fluctuation. Temperature below is in energy units.

## Mechanically generated trials

Take a mesoscopic region in two-dimensional shear, with background stress subtracted. Use the two deviatoric components $s=((\sigma_{xx}-\sigma_{yy})/2,\sigma_{xy})$. The local failure surface for a member of a family of regions is a circle of radius $s_c$. Suppose the energy barrier calibrated quasistatically is the elastic loading energy $E=V s_c^2/(2G)$ for region volume $V$ and shear modulus $G$. Treat the circle and the common $V/G$ as hypotheses to be checked. The pulse duration is long relative to unstable-mode response and short relative to the spacing between pulses. Subthreshold changes relax to the same metastable state before the next pulse. The deterministic drive changes the baseline negligibly over the conditional waiting interval, or the local prestress is held fixed while remote zones shear.

At Poisson times of intensity $\nu$ a packet of distant rearrangements delivers
$$s_M=\sum_j a_{Mj}(\cos4\theta_j,\sin4\theta_j).$$
For example use elastic far-field amplitudes proportional to inverse squared distance, sampled in circular shells excluding the near core, with independent uniform azimuths in each packet. Sign changes of the inclusions leave the isotropic law unchanged. Require $\max |a_{Mj}|\to0$ and $\sum a_{Mj}^2\to2v>0$. This many-weak-source limit is realizable with $M$ positions in a fixed annulus and individual moment scaled as $M^{-1/2}$, a controlled coarse-graining assumption. One can also condition on radii. The characteristic function is $\prod_j J_0(a_{Mj}|k|)$, tending to $\exp(-v|k|^2/2)$ since $\sum a^4\to0$. Independent packets therefore have two Gaussian components with variance $v$. No Boltzmann acceptance factor has been imposed.

## Law and quantitative tests

The projected pulse energy $W=V|s|^2/(2G)$ is exactly exponential in this limit. An instability occurs if $W>E$. Independent thinning gives
$$\Pr(\tau>t)=\exp[-\nu t e^{-E/T_m}],\qquad T_m=Vv/G.$$
This predicts the slope from stress data alone and the prefactor from pulse counts. In a strain-triggered packet model $\nu=\nu_\gamma|\dot\gamma|$ for a fixed number of packets per strain, while $T_m=V\sum_j a_j^2/(2G)$ in the limit. More drive can change frequency without changing activation temperature. Convergence of the radial distribution functions is uniform since the limit is continuous, hence so is relative rate convergence on every fixed bounded barrier interval. For finite packets if the maximum radial CDF discrepancy is $\delta$, relative rate error through $E_{\max}$ is at most $\delta e^{E_{\max}/T_m}$. A single estimate of the radial CDF thus tests all barrier levels simultaneously.

For iid Poisson trials and barrier-independent attempt frequency this description holds on an interval **iff** the survival function of deposited work has constant log slope there (and the intercept matches the assumed attempt rate). This gives rejection tests:

* For a single signed Gaussian projection with acceptance by magnitude and the same quadratic barrier the success law is $\mathrm{erfc}(\sqrt{E/T_m})$, not exponential. A single destabilizing sign gives half this probability. Anisotropic centered Gaussian components of variances $v_1,v_2$ have work Laplace transform $\prod_i(1+t Vv_i/G)^{-1/2}$, exponential only for equal variances.
* For a mixture of packet temperatures let $b=1/T$. The second derivative of log rate in $E$ is the variance of $b$ under exponential reweighting, strictly positive for genuine heterogeneity. Thus fitting one effective rate does not calibrate a second barrier.
* Without reset let the two stress components diffuse with generator $D\Delta$. Solving the disk exit equation gives mean waiting time $s_c^2/(4D)$ from the origin, hence inverse mean $2DV/(GE)$, with a nonexponential first-passage law. This is a distinct persistent-loading regime even if the short-time increments are Gaussian.

The activation regime makes no claim that a generic yielding saddle has the loading-energy exponent. A differing measured threshold-to-barrier map must be inserted into the radial survival function and retested.

## What two finite sources already change

[Nicolas, Martens and Barrat](https://arxiv.org/abs/1401.6340) already identify the distinction between transient perturbations allowing activation-like statistics and persistent changes yielding diffusive or faster escape. The specific additions are the two-component radial criterion, an explicit weak-source limit with its stress-based slope, and tests for departures from the assumed pulse ensemble. There is no derivation here of the post-pulse reset, absence of a near core, weak-source scaling or quadratic loading barrier in a sheared solid. Long-lived elastic kicks or heavy stress tails may invalidate them.

For a controlled comparison retain exactly two equal-amplitude pulses in each trial, each of length $a$ at independent uniform angles. Now each Cartesian variance is still $a^2$, so a Gaussian fit gives $T_m=Va^2/G$. But the work is $T_m(1+\cos\Theta)$ for a uniform relative angle $\Theta$. Hence for $0<E<2T_m$ the exact success probability is
$$
 \frac{1}{\pi}\arccos(E/T_m-1),
$$
and it vanishes at and above $2T_m$. At the mean barrier the actual probability is $1/2$ versus $e^{-1}$ in the Gaussian limit. This mismatch remains even at matched variance and exact reset. Thus a calibrated second moment alone cannot test applicability of the exponential law.
