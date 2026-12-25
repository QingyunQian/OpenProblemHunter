# A 5 K calibration of five Gurzhi ratios and an inertia constraint on the neutral resonance

Partial, retrospective 5 K calibration only. The observed higher-temperature ratios and an independently measured neutral mode remain unexplained.

The five 5 K values are reproduced to within 0.020, below the approximate published uncertainties 0.08–0.11. All five were available when selecting the law. They do not distinguish linear from quadratic residual-rate dependence. The same law overestimates several 30–50 K ratios. At the steep end of the estimated bLaSTO18 scattering slope the inertia budget requires a critically flattened resonance below about 21.4 meV.

## Realization

Use energy units throughout. A conducting component with normalized velocity $`v`$ couples to a neutral internal coordinate $`Q`$ via

```math
\dot v+M_b*v+g\dot Q=E,\qquad
\ddot Q+\delta\dot Q+\Omega^2Q=g v.
```

For example the coordinate could be an inversion-asymmetry-enabled transverse spin polarization (odd under time reversal as is $`v`$). A polar film normal permits coupling of in-plane velocity to the cross product of that normal and spin. Equivalently the lossless terms follow from a unit-mass displacement $`X`$ with interaction $`gQ\dot X`$ in the Lagrangian. The reciprocal forces cancel in the power balance of $`(v^2+\dot Q^2+\Omega^2Q^2)/2`$. This is a passive realization, even for large $`g`$. Multiple independent oscillators contribute additively.

Take a retarded background

```math
M_b(z)=\Gamma_0+4A\pi^2(k_BT)^2+A\Lambda^2 z/(z+\Lambda),\qquad z=0^+-i\omega.
```

Here $`A>0`$ and the large cutoff only implements local FL curvature. Both this function and $`g^2 z/(z^2+\delta z+\Omega^2)`$ are positive real for $`\operatorname{Re}z>0`$ (invert the latter and inspect $`z+\delta+\Omega^2/z`$). Thus the inverse conductivity in fixed Drude-weight units

```math
D/\sigma=z+M_b(z)+g^2 z/(z^2+\delta z+\Omega^2)
```

is causal and passive. For a temperature-independent normalization the dissipative addition is

```math
\Delta\Gamma=g^2\delta\omega^2/[(\Omega^2-\omega^2)^2+\delta^2\omega^2].
```

The static term vanishes. The optical coefficient becomes $`A+g^2\delta/\Omega^4`$, so $`p=2/\sqrt{1+q}`$ with $`q=g^2\delta/(A\Omega^4)`$. There is no positivity lower bound of one for this channel. For $`\delta=\sqrt2\Omega`$ the fractional reduction of its quadratic coefficient is at most $`(\omega/\Omega)^4`$, below 1.24 percent up to 10 meV for $`\Omega=30`$ meV. This illustrative energy is not extracted from the data.

## Five-point retrospective calibration

Suppose aligned scattering centers supply coherent mixing proportional to their density, and independent transport scattering gives residual rate proportional to that same density. Squaring the uniform vertex then gives a quadratic dependence. Random signs would invalidate this assumption. Allow an additional low-density unscreened mode whose relative oscillator strength per conducting carrier scales as inverse density (fixed active centers per volume, normalized by carrier density). In the sharp screening approximation, write $`n`$ in units of $`10^{20}`$ per cubic cm and $`\Gamma_0`$ in meV. The dimensionless calibration is

```math
q=(\Gamma_0/4.53)^2[6.7+(25.6/n)\mathbf1_{n<2.6}].
```

The diagnostic $`(4/p^2-1)(4.53/\Gamma_0)^2`$ is approximately 21.75, 16.01, 7.13, 6.28 and 6.72. All five values were known during model choice. Comparing the two high-density films is an internal consistency exercise. There is no held-out film or independent discrimination of powers here. The threshold is selected in the observed gap, not experimentally located.

A decisive next test is that the added zero-frequency reactive slope in the same normalization must be $`\Delta m=g^2/\Omega^2=q A\Omega^2/\delta`$. At critical flattening this gives $`\Delta m=q A\Omega/\sqrt2`$. Increasing the mode frequency to hide a rollover therefore increases the mass required. If a measured upper budget $`m_*`$ and a demanded flatness $`\eta`$ through $`\omega_*`$ violate

```math
m_*\ge q A\omega_*[(1-\eta)/\eta]^{1/4}/\sqrt2,
```

the single flattened pole fails irrespective of the disorder fit. This also clarifies why a local quadratic fit alone cannot choose between mechanisms.

## Temperature and reactive consistency

The values $`0.469,0.516,0.719,0.378,0.721`$ are a calibration at 5 K. In [Fig. 4(b)](https://arxiv.org/abs/2402.18767) the approximate 5 K uncertainties of 0.08–0.11 are much larger than a residual of 0.020. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7148#issuecomment-8060496462) points out 30–50 K readings near 0.27, 0.56 and 0.55 for bLaSTO18, LaSTO27 and bLaSTO73 respectively. The fixed law overshoots by about 0.20, 0.16 and 0.17. No higher-temperature fit is claimed.

Let $`S`$ be the coefficient of the measured quadratic scattering rate in inverse meV after dividing by the **total** low-frequency inertia $`m_{\rm tot}`$, so $`S=A(1+q)/m_{\rm tot}`$. At critical flattening the mode's inertia fraction is
```math
 \frac{\Delta m}{m_{\rm tot}}=
 S(1-p^2/4)\frac{\Omega}{\sqrt2}<1.
```
The inequality leaves positive bare and background inertia. The approximate bLaSTO18 slope range 0.05–0.07 per meV from Fig. 3 as estimated in the review gives fractions 1.00–1.40 for 30 meV and $`p=0.469`$. The numerical threshold is sensitive to graph reading near one, but 30 meV is not a consistent fit over the range. The corresponding upper limits are 29.93 and 21.38 meV. In general a common critically flattened mode must satisfy $`\Omega<\min_i\sqrt2/[S_i(1-p_i^2/4)]`$ over all films. This is an upper limit, with no all-film feasibility assertion. Enforcing a maximum curvature reduction of 1.24% through 10 meV gives a lower limit near 29.9 meV and is incompatible with the steep end of the slope range.

## Context and sources

I use the five films of arXiv:2402.18767 for calibration. The increment over assigning a separate optical coefficient per film is the passive realization, common scaling test, and a constraint tying the curvature to the reactive mass and bandwidth. No prior Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4540) · [arXiv 2402.18767](https://arxiv.org/abs/2402.18767)
