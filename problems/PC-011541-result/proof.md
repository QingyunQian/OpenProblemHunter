# Measured current contrast excludes Poisson count-only backaction at point c

**Partial result**. A conditional exclusion and quantitative alternatives for point (c). I use the linewidth convention in [Haldar et al., Eq. (2)](https://arxiv.org/pdf/2406.11383#page=3) and the 34 pA interdot contrast at the same detector setting.

The 190 MHz excess in $`\Gamma/(2\pi)`$ adds 95 MHz to the pole damping divided by $`2\pi`$. In the calibrated charge-axis model the required extra dephasing is $`D=0.914963`$ per ns. Independent Poisson counts with real positive amplitudes, no conditional phase and no hidden channel are excluded by the measured 34 pA contrast. Even with arbitrary occupation weights the required contrast is at least 293.18 pA. Using the 270 pA mean as well gives a sharp upper bound of 0.003569 per ns. An unobserved charge-sensitive channel and an energy-sensitive one both fit the residual but predict different population lifetimes.

## Calibration and physical model

Use ns and angular rates, with $`w=2\pi(6.716)`$ at the qubit-resonator crossing, $`t=2\pi(5.6)`$ the minimum splitting, $`\delta^2=w^2-t^2`$, and $`H/\hbar=(tX+\delta Z)/2`$ in the charge basis. The measured detector-off linewidth parameter is $`2\pi(0.710)`$. Keep the reported broadened-level contribution $`2\pi(0.250)`$ including its existing charge noise. For a concrete completion of these two scalar inputs, take homogeneous Bloch damping $`b=2\pi(0.480)`$ along all three directions, since $`(0.710+0.250)/2=0.480`$. This is realizable with downward energy relaxation at rate $`b`$ plus pure dephasing $`b/2`$. An affine source fixing the unperturbed polarization affects the residue but not the poles. The isotropic decay assumption is an extra model choice, testable by a lifetime measurement.

Allow a bias-activated, uncounted detector process, for example a neutral particle-hole excitation accompanying switching between internal detector configurations. A collision takes the same incoming environmental state into two normalized outgoing records with real overlap $`s`$ conditional on the charge. It transfers no net source-drain charge. At independent Poisson rate $`R`$ its reduced generator is

```math
\lambda(Z\rho Z-\rho),\qquad 2\lambda=R(1-s).
```

This follows by multiplying the off-diagonal element by $`s`$ per collision. It provides an explicit completely positive realization. For example use orthogonal outgoing records and the rate below. It is additional distinguishability outside the modeled single-level occupation noise. Recounting that same noise as an independent measurement would be unjustified. For a bias sweep one possible testable choice is $`R\propto |I|`$ with zero intercept, with the proportionality fitted only at point (c).

## Exact pole matching

Subtract the common damping from the dynamics. The remaining Bloch generator is precession about $`(t,0,\delta)`$ minus $`\operatorname{diag}(2\lambda,2\lambda,0)`$. Its characteristic polynomial is

```math
z[(z+2\lambda)^2+w^2]+2\lambda t^2.
```

Set its roots to $`-r,-y\pm i\widetilde w`$, where $`y=2\pi(0.095)`$. Coefficient matching gives

```math
r=4\lambda-2y,\qquad r[(2\lambda-r)^2+w^2]=2\lambda t^2,\qquad
\widetilde w^2=w^2+4\lambda^2-y^2-2ry.
```

The middle residual increases strictly between $`0.45`$ and $`0.46`$ since the derivative is $`4[(2\lambda-r)^2+w^2]-4r(2\lambda-r)-2t^2>0`$ there. The bracket gives $`\lambda=0.457481`$ per ns to six decimals. Thus the total coherence rate divided by $`2\pi`$ is 0.575 GHz and the fitted linewidth $`\Gamma/(2\pi)`$ is 1.150 GHz. The nonoscillatory pole acquires $`r/(2\pi)=0.10124`$ GHz and the oscillation shifts to 6.71547 GHz at the nominal crossing. At zero detuning the added coherence rate is exactly $`\lambda`$ in the underdamped regime, whereas at large detuning it tends to $`2\lambda`$. These are additional checks against the detuning sweep. The detector can change populations and therefore also the susceptibility amplitude.

## A competing fit and a current test

Instead allow dispersive scattering conditioned on the qubit energy eigenstate, with jump axis $`(tX+\delta Z)/w`$. A Poisson stream of orthogonal records at rate $`y`$ adds exactly $`y`$ to the oscillatory damping and leaves population decay and frequency unchanged. This second model is appropriate to a diagonal energy readout with unresolved outcomes. It yields the same current and coherence rate at (c). Even the charge model identifies only $`R(1-s)`$.

## Why the counts alone are too weak

[Haldar et al., Fig. 1(d) and the associated text](https://arxiv.org/pdf/2406.11383#page=2) give the change of detector current at the interdot transition $`(1,0)`$ to $`(0,1)`$ as 34 pA. The [discussion of Fig. 2(c)](https://arxiv.org/pdf/2406.11383#page=3) identifies the same $`V_b=1.4`$ mV and differential sensitivity $`-200`$ nS, with 270 pA current. Use the step as the conditional contrast and the current as a convex combination. The formerly suggested 510 and 30 pA currents would give a roughly 480 pA step. That example is incompatible with this calibration and is withdrawn.

Write $`I_+\ge I_-\ge0`$ and $`r_\pm=I_\pm/e`$, where one electron per ns corresponds to $`e=160.2176634`$ in pA ns. For independent Poisson increments, a single observed count channel, real nonnegative Kraus amplitudes and no hidden states, sum the square roots of the two Poisson probabilities over count number. The overlap over time $`T`$ is

```math
e^{-(r_++r_-)T/2}\sum_{n\ge0}\frac{(T\sqrt{r_+r_-})^n}{n!}
 =e^{-D_{\rm count}T},\qquad
 D_{\rm count}=\frac{(\sqrt{I_+}-\sqrt{I_-})^2}{2e}.
```

The same local generator follows by taking infinitesimal increments before evolving with the qubit Hamiltonian. The fit requires $`D=2\lambda`$. There is no second physical root at smaller contrast. In terms of $`D`$ the real-pole residual is $`2(D-y)[(2y-D)^2+w^2]-Dt^2`$. Its derivative is $`2w^2-t^2+2(2y-D)(4y-3D)\ge 2w^2-t^2-2y^2/3>0`$.

For every weighting, $`2eD_{\rm count}\le I_+-I_-`$ by the square-root inequality. Thus the required step is at least $`2eD\simeq293.186`$ pA. A 34 pA step gives at most $`0.106106`$ per ns even discarding the mean. The sharper envelope with mean $`\bar I`$ and step $`\Delta I`$ is

```math
D_{\max}=\frac{\big(\sqrt{L+\Delta I}-\sqrt L\big)^2}{2e},\qquad
 L=\max(0,\bar I-\Delta I).
```

Indeed $`I_-`$ runs from $`L`$ to $`\bar I`$, and at fixed contrast the square-root difference decreases with the lower current. This proves sharpness, or a supremum for strictly positive weights. With $`\bar I=270`$ and $`\Delta I=34`$ pA, the largest rate occurs at $`(270,236)`$ pA and is $`0.00356885`$ per ns. At equal weights $`(287,253)`$ pA it is $`0.00334368`$ per ns, short by a factor of about 274. Even assigning the entire count record to the extra charge-axis term leaves at least $`0.91139`$ per ns of that term unexplained. This last subtraction presumes additive dephasing on the same axis. One must avoid attributing any already modelled noise twice.

## An alternative that preserves the measured contrast

As a separate testable model, allow a count-dependent phase through one jump $`L_c=\mathrm{diag}(\sqrt{r_+},e^{i\varphi}\sqrt{r_-})`$. Its dissipator on the upper coherence multiplies by

```math
-D_{\rm count}-\sqrt{r_+r_-}(1-\cos\varphi)-i\sqrt{r_+r_-}\sin\varphi.
```

Thus the charge-axis damping can match the required $`D`$ without changing the count statistics if $`\cos\varphi=1-(D-D_{\rm count})/\sqrt{r_+r_-}`$. At equal weights the principal magnitude is about 1.0951 radians. The same jump produces a signed detuning shift of magnitude $`2\pi`$ times 0.2380 GHz. This fits the preceding poles **only if** the detuning in the fit is calibrated after this shift, or the shift is compensated. An uncompensated comparison must solve for the displaced crossing. A neutral real-overlap channel has no such coherent term. Phase-resolved detection or a separately calibrated detuning shift would test this interpretation. This construction goes beyond the count-only hypothesis and is not evidence that this phase occurs in the device.

To discriminate, compare the population pole at the same detuning, resolve the dispersive shift after calibrating static shifts, and repeat at fixed current on opposite bias polarities. Extra particle-hole channels should also be tested for onset at detector excitation thresholds by finite-frequency noise spectroscopy. A linewidth alone cannot establish their presence.

## Context and sources

I take the detector-off and single-level rates, current, tunnel splitting and resonator frequency from Haldar et al. (2406.11383). I keep the reported 250 MHz contribution fixed and solve for the extra channel with its nonsecular poles, together with a bound on a count-only interpretation. I found no earlier solution on the card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11541) · [arXiv 2406.11383](https://arxiv.org/abs/2406.11383)
