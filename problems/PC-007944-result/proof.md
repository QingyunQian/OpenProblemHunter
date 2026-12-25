# Identical expansion spectra with different velocity exponents and a conditional scaling law

Relation and non-identifiability for a fixed snapshot ensemble in quasi-two dimensions, with explicit release, flow and higher-statistics assumptions.

Assume $`E_v(k)\propto k^3 n(k)`$ over the fitted band with small out-of-band increment errors. Establishing this proportionality in a physical vortex or sound flow is open here. All counterexamples below are vortex-free compressible waves. They do not settle higher moments for vortex-dominated flows. Under spectral dominance and ballistic readout, $`n(k)\sim k^{-\alpha}`$ implies $`\zeta_2=\alpha-4`$ for $`4<\alpha<6`$. I construct ensembles with exactly the same momentum distribution, the same second-order exponent, and distinct higher-order exponents. Even second order fails without a flow restriction.

## Conditional translation

Use the occupation per Fourier area, not the shell total. In a homogeneous isotropic bulk take the trace increment $`S_2=\langle|\delta v|^2\rangle`$ and normalize the shell spectrum by $`\int E_v(k)dk=\langle |v|^2\rangle/2`$. Angular integration gives

```math
S_2(\ell)=4\int E_v(k)[1-J_0(k\ell)]dk.
```

Suppose $`E_v(k)`$ is proportional on the fitted band to $`k^3 n(k)`$ with negligible residual. This is a substantive hypothesis. It requires the gradient energy in the field Fourier modes to trace the selected velocity spectrum after density weighting, core and sound corrections. Integrated kinetic energy equality alone is insufficient. Then set $`u=k\ell`$. The integral of $`u^{3-\alpha}(1-J_0(u))`$ converges precisely for the stated open range because the bracket is quadratic near zero and tends to one at infinity. In a broad band the relative missing power-law tails are of orders $`(k_{\min}\ell)^{6-\alpha}`$ and $`(k_{\max}\ell)^{4-\alpha}`$. Actual out-of-band increments must also be small. The special exponent $`14/3`$ gives $`2/3`$. If the normalized increment has scale-independent absolute $`p`$th moment then $`\zeta_p=p(\alpha-4)/2`$. More generally add the log slope of $`S_p/S_2^{p/2}`$. That slope requires extra data.

### Velocity convention at cores

In vortex-containing data fix a density floor $`\rho_*>0`$ before varying separation and use
```math
 v_*=\frac{\hbar}{m}\frac{\operatorname{Im}(\bar\psi\nabla\psi)}
                   {\max(|\psi|^2,\rho_*)},\qquad
 S_p(\ell)=\langle|v_*(x+\ell e)-v_*(x)|^p\rangle_{x,e}.
```
Use that same velocity for $`E_v`$, with the same spatial window and ensemble. At a simple zero the current vanishes linearly, so this field stays bounded there. Without regularization, near just one endpoint a singly quantized vortex would contribute a radial integral proportional to $`\int_0^a r^{1-p}dr`$ even for separation much larger than $`a`$. It diverges for $`p\ge2`$, logarithmically at equality. Any physical application needs a floor-sensitivity check. For the positive-density bulk examples below choose the floor below their density minimum so it has no effect on the spatial averages.

## Equal spectra, different intermittency

In a periodic square of side $`2\pi`$ pick a dyadic wave number $`k_j=2^j`$, $`1\le j\le J`$, with probability $`p_j\propto2^{-b j}`$, $`b>0`$. Draw a uniform phase $`U`$. At the sampling time use a normalized field proportional to

```math
\psi_j(x,y)=1+i a_j\cos(k_j x+U),\qquad
a_j^2/(1+a_j^2/2)=d_0\,2^{-m j}/p_j.
```

Fix $`m=8/3`$ and choose $`b=1/3`$ or $`2/3`$, with $`d_0=0.01`$ in both. All amplitudes are below one. The averaged weight in the pair of side modes is $`d_0 2^{-m j}/2`$ in both ensembles. The central weights agree by normalization. Randomizing between x and y also gives identical radially binned occupations.

In units $`\hbar/M=1`$, the x velocity is $`-a_j k_j\sin t/(1+a_j^2\cos^2 t)`$, $`t=k_j x+U`$. Its phase-averaged increment moment at separation $`\ell`$ is at most a constant times $`(a_j k_j)^p\min(1,k_j\ell)^p`$ by bounded derivatives. For $`1\le k_j\ell\le2`$ it is also bounded below by a positive constant times $`(a_j k_j)^p`$ by continuity and absence of any such period. With x increments or angular averaging over a fixed set of directions the same lower scaling follows. Since $`a_j\asymp 2^{-(m-b)j/2}`$, summing the geometric tails on both sides of $`k_j\ell\sim1`$ gives two-sided scaling

```math
\zeta_p=b+p((m-b)/2-1),\qquad 0<\zeta_p<p.
```

Here scaling means comparability with constants on the interior dyadic range. Both choices yield $`\zeta_2=2/3`$, whereas the fourth exponents are 1 and $`2/3`$. Replacing $`i`$ by one preserves every momentum weight and makes the wave everywhere positive real, so all velocity increments vanish. These are compressible controls on inference.

## Release and trap check

For a freely expanding finite wave packet the rescaled density at $`x=\hbar t k/M`$ is exactly proportional to the modulus squared of the initial Fourier transform after multiplying by $`\exp(iM|r|^2/(2\hbar t))`$, by the free propagator. For support radius $`R`$ the amplitude error from neglecting this factor is at most $`MR^2\|\psi\|_1/(2\hbar t)`$ in the unnormalized transform. Require this small relative to the fitted signal, or correct the near-field transform. An interacting release requires independent calibration of momentum redistribution. For a large trapped plateau the counterexamples can be multiplied by a common real smooth envelope. With Fourier support narrower than half the minimum peak separation the sidebands remain disjoint and normalization and spectral equality persist exactly. In the plateau the phase gradient is unchanged. Smooth nonnegative band-limited envelopes can be formed by squaring a low-bandwidth real packet.

For turbulence comparison use an interior window with many wavelengths and a narrow spectral window kernel compared with $`k`$, matched decay time, and scales above vortex cores and below trap variation. Check the velocity decomposition and density weighting in that window, the extra normalized moments and a release-time or interaction-strength convergence scan before assigning common scaling.

## Context and sources

The BEC turbulence sources motivate the vortex-dominated special case and the distinction between flow and wave occupations. The contribution is a normalized counterexample family with identical spectra at every cutoff and explicit conditions on the trap and time of flight. I found no previous Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7944) · [arXiv 2408.04715](https://arxiv.org/abs/2408.04715) · [arXiv 1111.6127](https://arxiv.org/abs/1111.6127) · [arXiv 2204.08544](https://arxiv.org/abs/2204.08544) · [arXiv 2607.22244](https://arxiv.org/abs/2607.22244)
