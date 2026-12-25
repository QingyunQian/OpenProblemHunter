# A passive disorder-assisted neutral resonance can reproduce all five subunit Gurzhi ratios

A constructive transport mechanism and a joint phenomenological calibration. The mode and density crossover are hypotheses with separate reactive and optical tests.

The extra curvature needed relative to the thermal channel is $`4/p^2-1`$. Coherent mixing with a damped neutral current supplies precisely this positive term without extra dc resistance. A common disorder law with a low-density channel gives $`p=0.469,0.516,0.719,0.378,0.721`$ in increasing density order, each within 0.020 of the central values.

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

## One law and a stringent independent check

Suppose aligned scattering centers supply coherent mixing proportional to their density, and independent transport scattering gives residual rate proportional to that same density. Squaring the uniform vertex then gives a quadratic dependence. Random signs would invalidate this assumption. Allow an additional low-density unscreened mode whose relative oscillator strength per conducting carrier scales as inverse density (fixed active centers per volume, normalized by carrier density). In the sharp screening approximation, write $`n`$ in units of $`10^{20}`$ per cubic cm and $`\Gamma_0`$ in meV. The dimensionless calibration is

```math
q=(\Gamma_0/4.53)^2[6.7+(25.6/n)\mathbf1_{n<2.6}].
```

The diagnostic $`(4/p^2-1)(4.53/\Gamma_0)^2`$ is approximately 21.75, 16.01, 7.13, 6.28 and 6.72. In particular the two nearly matched high-density films test the rate effect separately from the low-density excess. Fixing 6.7 from the clean high-density film and using the two low-density excesses leaves the dirty high-density film as a consistency check. The threshold is selected in the observed gap, not experimentally located.

A decisive next test is that the added zero-frequency reactive slope in the same normalization must be $`\Delta m=g^2/\Omega^2=q A\Omega^2/\delta`$. At critical flattening this gives $`\Delta m=q A\Omega/\sqrt2`$. Increasing the mode frequency to hide a rollover therefore increases the mass required. If a measured upper budget $`m_*`$ and a demanded flatness $`\eta`$ through $`\omega_*`$ violate

```math
m_*\ge q A\omega_*[(1-\eta)/\eta]^{1/4}/\sqrt2,
```

the single flattened pole fails irrespective of the disorder fit. This also clarifies why a local quadratic fit alone cannot choose between mechanisms.

## Context and sources

I use the five films of arXiv:2402.18767 for calibration. The increment over assigning a separate optical coefficient per film is the passive realization, common scaling test, and a constraint tying the curvature to the reactive mass and bandwidth. No prior Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4540) · [arXiv 2402.18767](https://arxiv.org/abs/2402.18767)
