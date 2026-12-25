# An intermolecular correlation erasure test for vibrational polaritons and its absolute fluctuation-response signal

A constructive answer for the allowed molecular polarization observable, a joint thermal reference and two controlled preparations. A linear infrared-active molecular ensemble with realistic frequency and splitting. Includes a bound uniform in waiting time.

Erasing only intersite molecular covariances in the reduced molecular state by phase scrambling produces a calculable equal-time fluctuation-response deficit. At 300 K the deficit in the resonant carbonyl example approaches less than one part per million of vacuum variance. Cavity-only stochastic excitation gives order-one excess at a beat maximum, carried almost entirely by the sum of intermolecular terms. Neither signal needs glassy aging.

## Reference with no factorization of light and matter

Set $`\hbar=1`$. Write $`B=\sum b_i/\sqrt N`$ for the bright combination of $`N`$ identical harmonic molecular vibrations. Use the resonant rotating-wave Hamiltonian

```math
H=\omega(a^\dagger a+\sum b_i^\dagger b_i)+G(a^\dagger B+B^\dagger a),\quad 0<G<\omega.
```

The molecular observable is $`X=(B+B^\dagger)/\sqrt2`$ and the probe is $`-f X`$. This is a linear low-fluence IR model. The two normal frequencies are $`\omega_\pm=\omega\pm G`$ with equal molecular weights. For the **joint** Gibbs state let $`n_\pm=n_B(\omega_\pm)`$, $`n_0=n_B(\omega)`$, $`m=(n_++n_-)/2`$, $`h=(n_+-n_-)/2`$. Then $`\langle a^\dagger B\rangle=h`$ and

```math
\langle b_i^\dagger b_j\rangle=n_0\delta_{ij}+(m-n_0)/N.
```

With $`C`$ the connected symmetrized correlation and $`R`$ the retarded response, for positive lag $`u`$,

```math
R(u)=\tfrac12\sum_\pm\sin\omega_\pm u,\quad
 C_{\rm eq}(u)=\tfrac14\sum_\pm \coth(\omega_\pm/2k_BT)\cos\omega_\pm u.
```

These implement the quantum fluctuation-dissipation relation line by line. Because the commutator is scalar the response is unchanged by either preparation. Consequently the excess over this reconstruction at waiting time $`s`$ is an unambiguous two-time residual with no effective-temperature convention.

## Remove correlations or inject noise

Average over independent fast local phase signs $`b_j\mapsto\pm b_j`$ at time zero, preserving all single-molecule marginals. This is an ideal random phase mask, equivalently an ensemble of phase shifts by zero or pi. The bright occupation changes by $`-D=-(1-1/N)(m-n_0)`$ while its coherence with the photon changes by $`-h`$. With $`t=s+u`$, use $`B(t)=e^{-i\omega t}(B\cos Gt-ia\sin Gt)`$. Multiplication gives

```math
\Delta C(t,s)=-D\cos Gt\cos Gs\cos\omega u+h\sin Gu\sin\omega u.
```

In particular $`\Delta C(s,s)=-D\cos^2 Gs`$ contains **only** the removed intermolecular term. The coherence term is independent of waiting time and drops out under waiting-time subtraction. The residual is bounded by $`D+|h|`$. Convexity gives $`D>0`$ for $`N>1,T>0`$. At weak coupling it is $`(1-1/N)G^2 n_B''(\omega)/2+O(G^4)`$, negligible in the low temperature limit. This directly quantifies the response mismatch attributable to those equilibrium correlations.

Instead displace only the photon with a circular complex random amplitude of zero mean and variance $`P`$. Define the ensemble before subtracting the mean. Then

```math
\Delta C(t,s)=P\sin Gt\sin Gs\cos\omega u.
```

Each molecule's displacement amplitude is identical and smaller by $`1/\sqrt N`$, so the $`i\ne j`$ terms account for fraction $`1-1/N`$ of the collective excess, while a local readout sees only $`1/N`$. A repeatable fixed displacement gives zero connected excess when its deterministic mean is removed. This is an important preparation control. At fixed injected noise the absolute excess is temperature independent, and its equal-time relative magnitude is divided by $`m+1/2`$. Decay of the prepared normal-mode amplitudes at a common rate $`\gamma`$ multiplies both residuals by $`e^{-\gamma(t+s)}`$ for linear relaxation with stationary reference noise. This last prescription is for the excess over a matched unpumped trace.

## Scale and falsification

Use a W(CO)6 carbonyl line at 1983 inverse cm and a collective splitting of 37 inverse cm, representative of the IR measurements. Convert wavenumbers to angular rates with $`2\pi c`$. The small splitting-to-line ratio supports use of the rotating-wave model for a first test. At 300 K the thermal occupations of the two lines are about $`8.10`$ and $`6.78`$ times $`10^{-5}`$. Their mean exceeds the uncoupled occupation by about $`2.9\times10^{-7}`$, so the equal-time erasure effect is below one part per million of vacuum variance. Counter-rotating terms, disorder and imperfect masks can easily matter at that precision.

For $`P=1`$ and Lorentzian intensity FWHM 8 inverse cm ($`\gamma=\pi c\,8`$), the equal-time excess at 0.45 ps is about 0.508, falling below $`10^{-5}`$ at 0.90 ps. Halving the splitting gives 0.253 and 0.258 respectively. Thus the covariance mechanism is sufficient for a finite collective signal after noise injection, even when each individual molecule is very weakly excited. The equilibrium pair term in this model cannot explain an order-one erasure signal. Either effect is oscillatory or decaying. Persistent waiting-time scaling beyond the mode lifetime would require other physics.

## Context and sources

The motivation is the collective-correlation question of arXiv:2605.01551 and microscopic modeling in arXiv:2509.10111. I use the frequency and splitting scales of the two-dimensional IR study of vibrational polaritons linked below. The contribution is the paired preparation test, quantitative thermal upper scale and explicit decomposition of the pump signal. No earlier Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4756) · [arXiv 2605.01551](https://arxiv.org/abs/2605.01551) · [arXiv 2509.10111](https://arxiv.org/abs/2509.10111) · [Source 3](https://escholarship.org/uc/item/4tp7w2n9)
