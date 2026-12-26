# Discrete gyroscopic interference of a noisy asymmetric rotor with a pole expansion

**Partial result**. Partial benchmark for a stretched asymmetric rotor and a commuting field-noise channel. General initial alignment, stronger asymmetry and long-time error control remain open.

For constants 1.02, 0.98, 1.60 ($`b=0.01`$ against 0.6), exact $`m=k=j`$ in each component, commuting dephasing at 0.04 and lower spins 6, 12, 24 and 48, the uncorrected complex fringe error is below 0.0015 on the 101 sampled times through 5. The stronger-asymmetry and initial-mixture tests exceed it. At large spin the spacing alone gives phase error about $`0.000333t`$ before wrapping in the absence of damping. The long-time accuracy here is numerical. The spacing correction is the zero-point term of the Bohr–Mottelson harmonic wobbling formula for a triaxial rotor. See [arXiv:1411.7130, Eqs. (12)–(14)](https://arxiv.org/pdf/1411.7130) and [arXiv:nucl-th/0412074, Eqs. (3)–(6)](https://arxiv.org/pdf/nucl-th/0412074). Here the spin points along the axis with largest rotational constant, so the oscillator lowers the energy from the upper pole. I apply this known formula to a stretched-state orientation fringe under commuting dephasing and compare the errors with full parity-sector evolution, including a preparation control.

## Regime and retained actions

Use $`\hbar=1`$ and

```math
H=J^2+0.6 K_z^2+0.01(K_+^2+K_-^2)
```

where $`K`$ denotes body components, $`J_z`$ a laboratory projection. Thus the three rotational constants are $`1.02,0.98,1.60`$. Use the stretched states $`|j,j,j\rangle`$ in the $`j,m,k`$ convention, with amplitudes $`c_j`$ supported near a large $`j_0`$. Their orientation wavefunctions in a consistent Wigner convention are proportional to $`e^{ij(\alpha+\gamma)}\cos^{2j}(\beta/2)`$, concentrated to angles of order $`j^{-1/2}`$. Replace the two transverse components by their classical north-pole motion (zero wobble). Retain the symmetric-top quantum action and zero-point term

```math
E_j=1.6j^2+j.
```

This uses only the occupied action window, independent of the cubic cutoff. Keeping the discrete curvature preserves rephasing.

For a white fluctuation of a longitudinal magnetic field with angular phase variance $`2Dt`$ the unitary trajectories multiply $`c_j`$ by $`\exp[-i E_jt-i j\sqrt{2D}W_t]`$ with a single real Wiener process. The exact stochastic term commutes with all body terms and averaging gives $`-D[J_z,[J_z,\rho]]`$. It requires no quantum jumps between different $`j`$.

## Observable and controlled window

Measure the real and imaginary parts of $`e^{i(\alpha+\gamma)}\cos^2(\beta/2)`$, combinations of entries of the orientation matrix. Multiplication raises both projections by one in this convention. Between stretched states its matrix element is $`d_j=\sqrt{(2j+1)/(2j+3)}`$ by normalization. The predicted fringe is

```math
e^{-Dt}\sum_j d_j c_{j+1}^* c_j e^{i(E_{j+1}-E_j)t}.
```

The spacings step by 3.2, allowing envelope revivals at $`2\pi/3.2`$.

A conservative error window follows by Duhamel. With coefficient $`b=0.01`$ on the ladder squares the omitted coupling norm on the stretched state is $`2|b|\sqrt{j(2j-1)}`$. Orthogonality of $`j`$ sectors bounds state error by time times the rms of these norms, and absolute fringe error by twice that. Thus the approximation is controlled even at arbitrarily large spin for $`|b|j_{\max}t\ll1`$. For longer times use the spacing correction and check convergence as below. The conservative bound is not used to claim long-time uniform accuracy.

## Applying the Bohr–Mottelson wobbling formula

The spacing correction is the zero-point term of the Bohr–Mottelson harmonic wobbling formula for a triaxial rotor. See [arXiv:1411.7130, Eqs. (12)–(14)](https://arxiv.org/pdf/1411.7130) and [arXiv:nucl-th/0412074, Eqs. (3)–(6)](https://arxiv.org/pdf/nucl-th/0412074). Here the spin points along the axis with largest rotational constant, so the oscillator lowers the energy from the upper pole. I apply this known formula to a stretched-state orientation fringe under commuting dephasing and compare the errors with full parity-sector evolution, including a preparation control.

At fixed $`j`$, $`k=j-2`$ is lower by $`2.4(j-1)`$. The second-order diagonal shift for $`j>2`$ is $`4b^2j(2j-1)/[2.4(j-1)]`$. Coupling to the other pole requires $`j`$ steps. In a transverse oscillator expansion, set $`K_z=j-N`$ and $`K_-\simeq\sqrt{2j}\,a^\dagger`$. At fixed excitation number the term linear in $`j`$ relative to $`E_j`$ is the quadratic oscillator $`-1.2 N+2b(a^2+a^{\dagger2})`$. Diagonalizing its two quadratures gives the pole spacing correction $`0.6-\sqrt{0.36-4b^2}`$, about 0.00033343. In the principal-axis convention $`A_1=1+2b,\ A_2=1-2b,\ A_3=1.6`$ the harmonic top energy is
```math
A_3 j(j+1)-2j\sqrt{(A_3-A_1)(A_3-A_2)}\,(n+1/2).
```
At $`n=0`$ the coefficient of $`j`$ is $`1.6-\sqrt{0.58\cdot0.62}\simeq1.00033343`$ for the baseline. Subtracting the frozen value 1 gives the quoted shift. Only the leading large-spin oscillator approximation is used here. It is not needed to reproduce the uncorrected error table.

## Full quantum comparison

Use equal amplitudes at $`j,j+1`$ and $`D=0.04`$. The full rotor Hamiltonian preserves $`j,m`$ and body parity. Starting at either stretched state, **all** $`k=j,j-2,\ldots,-j`$ are retained, including the opposite pole. Real Jacobi diagonalization gives the exact sector evolution up to roundoff. The exact orientation matrix element from $`k`$ to $`k+1`$ is $`d_j`$ times

```math
\sqrt{(j+k+1)(j+k+2)/[(2j+1)(2j+2)]}
```

by the maximal-spin Clebsch–Gordan product. Normalize the signal by $`d_j/2`$ and compare complex values at $`0,0.05,\ldots,5`$. The shift compares the highest levels of the two occupied parity blocks.

|lower spin|exact gap|gap minus pole-freezing estimate|max signal error|
|---|---|---|---|
|6|21.8003279|0.0003279|0.0014323|
|12|41.0003322|0.0003322|0.0014312|
|24|79.4003331|0.0003331|0.0014307|
|48|156.2003334|0.0003334|0.0014281|

This benchmark measures coherent oscillations including decay, rather than populations alone. The stochastic average was taken analytically for both evolutions.

## Sensitivity outside the quoted test

At time 5 twice the rms omitted-coupling estimate times time is 3.47, 6.86 and 13.65 for the last three pairs. It exceeds even the trivial two-unit bound on the absolute difference of two unit-bounded signals. The accuracy there rests on the direct calculation. For two unit-amplitude fringes the spacing contribution alone is $`2|\sin(\Delta t/2)|`$ undamped. With the original large-spin spacing shift $`\Delta\simeq0.0003334`$ it grows initially as $`0.0003334t`$, not uniformly in time.

For the lower spin 48 the expanded check uses the same grid and damping. The mixed input is an incoherent 99:1 mixture of two coherent adjacent-spin packets, with $`k=j`$ and $`k=j-2`$ respectively in each occupied spin, both at $`m=j`$. It is compared to the original stretched prediction with the same normalization. The correction uses $`0.6-\sqrt{0.36-4b^2}`$ only.

| $`b`$ | nonstretched fraction | original max error | corrected max error |
|---:|---:|---:|---:|
|0.01|0|0.001428|0.000272|
|0.05|0|0.036260|0.006865|
|0.10|0|0.151078|0.028279|
|0.01|0.01|0.019040|0.019041|

Changing the spacing helps the more asymmetric pure inputs on this grid and does not repair the missed initial component. This example fixes the mixing convention explicitly. Other preparations need their own comparison.


## Context and sources

[arXiv:2110.01301](https://arxiv.org/abs/2110.01301) already treats weakly asymmetric rotors by retaining symmetric-top states with a modified rotational spectrum and uses a Monte Carlo unraveling of residual-gas decoherence, Eq. (11). I use a different commuting noise channel permitting analytic averaging.

The spacing correction is the zero-point term of the Bohr–Mottelson harmonic wobbling formula for a triaxial rotor. See [arXiv:1411.7130, Eqs. (12)–(14)](https://arxiv.org/pdf/1411.7130) and [arXiv:nucl-th/0412074, Eqs. (3)–(6)](https://arxiv.org/pdf/nucl-th/0412074). Here the spin points along the axis with largest rotational constant, so the oscillator lowers the energy from the upper pole. I apply this known formula to a stretched-state orientation fringe under commuting dephasing and compare the errors with full parity-sector evolution, including a preparation control.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6629) · [arXiv 2102.00992](https://arxiv.org/abs/2102.00992) · [arXiv 2110.01301](https://arxiv.org/abs/2110.01301)
