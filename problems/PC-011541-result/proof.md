# Two distinguishable backaction channels for the excess charge-qubit linewidth at point c

Quantitative detector extensions and an identifiability test at the quoted operating point. The linewidth is modeled as the decay of the oscillatory susceptibility pole.

An extra neutral scattering channel distinguishing charge states at an effective rate $`1.8298`$ per ns reproduces the 190 MHz excess and predicts an extra population decay rate of about $`2\pi`$ times 202 MHz. An alternative energy-sensitive phase channel fits the same linewidth without that relaxation. The dc current and one linewidth do not identify the extra mechanism.

## Calibration and physical model

Use ns and angular rates, with $`w=2\pi(6.716)`$ at the qubit-resonator crossing, $`t=2\pi(5.6)`$ the minimum splitting, $`\delta^2=w^2-t^2`$, and $`H/\hbar=(tX+\delta Z)/2`$ in the charge basis. The measured detector-off linewidth parameter is $`2\pi(0.710)`$. Keep the reported broadened-level contribution $`2\pi(0.250)`$ including its existing charge noise. For a concrete completion of these two scalar inputs, take homogeneous Bloch damping $`b=2\pi(0.960)`$ along all three directions. This is realizable with downward energy relaxation at rate $`b`$ plus pure dephasing $`b/2`$. An affine source fixing the unperturbed polarization affects the residue but not the poles. The isotropic decay assumption is an extra model choice, testable by a lifetime measurement.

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

Set its roots to $`-r,-y\pm i\widetilde w`$, where $`y=2\pi(0.190)`$. Coefficient matching gives

```math
r=4\lambda-2y,\qquad r[(2\lambda-r)^2+w^2]=2\lambda t^2,\qquad
\widetilde w^2=w^2+4\lambda^2-y^2-2ry.
```

The middle residual increases strictly between $`0.91`$ and $`0.92`$ since the derivative is $`4[(2\lambda-r)^2+w^2]-4r(2\lambda-r)-2t^2>0`$ there. The bracket gives $`\lambda=0.914899`$ per ns to six decimals. Thus the total coherence rate divided by $`2\pi`$ is 1.150 GHz as required. The nonoscillatory pole acquires $`r/(2\pi)=0.20244`$ GHz and the oscillation shifts to 6.71390 GHz at the nominal crossing. At zero detuning the added coherence rate is exactly $`\lambda`$ in the underdamped regime, whereas at large detuning it tends to $`2\lambda`$. These are additional checks against the detuning sweep. The detector can change populations and therefore also the susceptibility amplitude.

## A competing fit and a current test

Instead allow dispersive scattering conditioned on the qubit energy eigenstate, with jump axis $`(tX+\delta Z)/w`$. A Poisson stream of orthogonal records at rate $`y`$ adds exactly $`y`$ to the oscillatory damping and leaves population decay and frequency unchanged. This second model is appropriate to a diagonal energy readout with unresolved outcomes. It yields the same current and coherence rate at (c). Even the charge model identifies only $`R(1-s)`$.

For a more restrictive readout hypothesis take only independent Poisson counts with conditional rates $`r_0,r_1`$, no conditional phase and no hidden channel. The affinity of the count laws in time $`T`$ is $`\exp[-T(\sqrt{r_0}-\sqrt{r_1})^2/2]`$ by summing the Poisson series. For ideal positive-amplitude records the dephasing rate is therefore at most $`(r_0+r_1)/2`$. If this arithmetic mean is the reported 270 pA divided by electron charge, it equals 1.68521 per ns, below the 1.82980 per ns required in the charge model even granting the entire count record to the excess. This conditional exclusion does not apply to unknown unequal occupation weights, correlated transport or hidden scattering phases. One should measure both clamped-state currents and count statistics before using it.

To discriminate, compare the population pole at the same detuning, resolve the dispersive shift after calibrating static shifts, and repeat at fixed current on opposite bias polarities. Extra particle-hole channels should also be tested for onset at detector excitation thresholds by finite-frequency noise spectroscopy. A linewidth alone cannot establish their presence.

## Context and sources

I take the detector-off and single-level rates, current, tunnel splitting and resonator frequency from Haldar et al. (2406.11383). I keep the reported 250 MHz contribution fixed and solve for the extra channel with its nonsecular poles, together with a bound on a count-only interpretation. I found no earlier solution on the card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11541) · [arXiv 2406.11383](https://arxiv.org/abs/2406.11383)
