# Discrete gyroscopic interference of a noisy asymmetric rotor with a pole expansion

Strong alignment by rapid spin about a principal axis. A reduced action and phase model, stochastic magnetic torque and comparison to the full quantum evolution in the occupied sectors.

Keeping the discrete spin action but treating transverse wobble about a classical pole yields a one-index evolution. For the stated asymmetric rotor, the simplest version has normalized complex fringe error below 0.0015 at all 101 sampled times for each of four packet pairs. The next spacing shift approaches 0.0003334 in the chosen frequency units.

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

## Wobble correction

At fixed $`j`$, $`k=j-2`$ is lower by $`2.4(j-1)`$. The second-order diagonal shift for $`j>2`$ is $`4b^2j(2j-1)/[2.4(j-1)]`$. Coupling to the other pole requires $`j`$ steps. In a transverse oscillator expansion, set $`K_z=j-N`$ and $`K_-\simeq\sqrt{2j}\,a^\dagger`$. At fixed excitation number the term linear in $`j`$ relative to $`E_j`$ is the quadratic oscillator $`-1.2 N+2b(a^2+a^{\dagger2})`$. Diagonalizing its two quadratures gives the pole spacing correction $`0.6-\sqrt{0.36-4b^2}`$, about 0.00033343. This semiclassical estimate resums the leading wobble terms. It is not needed to reproduce the uncorrected error table.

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

## Context and sources

The rotor and interferometry references motivate retaining rotational coherence. The contribution is a specific near-axis reduction with a quantified discarded-wobble error, a noise unraveling and direct untruncated sector comparisons. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6629) · [arXiv 2102.00992](https://arxiv.org/abs/2102.00992) · [arXiv 2110.01301](https://arxiv.org/abs/2110.01301)
