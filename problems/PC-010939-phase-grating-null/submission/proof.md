# A phase-cycled classical zero with a uniform ten-megadalton wave margin

An equal-interval Talbot–Lau test with bounded velocity or mass dispersion and a phase-only central grating.

A joint phase harmonic cancels arbitrary incident transverse phase space and permits tuning the classical kick response to a Bessel zero. At a nominal half-Talbot flight and up to five percent recoil-parameter spread, the normalized wave coefficient exceeds the classical one by more than .20. Measurement of this harmonic remains open.

## Signal extraction

Use period $d$, $k=2\pi/d$, equal free intervals $T$ and recoil parameter $\eta=\hbar k^2T/M$. Use thin first and last masks with nonzero first *intensity* Fourier coefficients and central amplitude $\exp[i\phi\cos(kx)]$. Translate the three grating phases independently and take the complex Fourier coefficient of the total transmitted counts at joint indices $(1,-2,1)$, or their simultaneous negatives. Normalize by the two measured outer intensity coefficients and incident flux. Uniform random independent phase tags avoid aliasing. This requires stable incident flux or a separate monitor. It does not divide by counts conditional on a particular phase.

To see why the source cancels, propagate the final $e^{ikx}$ harmonic backwards through a free interval. Its Weyl symbol becomes $e^{ik(x+pT/M)}$. The middle phase gate multiplies this symbol by the product of its amplitude and conjugate at displacements $\pm\hbar kT/(2M)$, giving $\exp[-2i\phi\sin(kx)\sin(\eta/2)]$ up to the shift convention. This follows directly by evaluating the position kernel of the translation. Taking the middle index $-2$ reverses the spatial wavevector. The next backward free shear cancels the momentum term. The first gate therefore acts by intensity only and the first index leaves the identity. For classical particles the same steps use the impulse $-\hbar k\phi\sin(kx)$, giving the same formula with $2\sin(\eta/2)$ replaced by $\eta$.

The even index makes the sign immaterial. The two coefficients are

$$Q=J_2(2\phi\sin(\eta/2)),\qquad C=J_2(\phi\eta).$$

The model assumes the phase tag affects no other part of propagation, paraxial free motion, fixed calibrated $\phi$ and equal intervals for each particle.

## A robust setting

Use $\eta_0=\pi$ and $\phi=j_{2,1}/\pi$ with the first positive zero $j_{2,1}$ of $J_2$. At $M=10^7$ u and $d=100$ nm this gives $T=Md^2/(2h)$ about .1253 seconds per interval. The nominal values are $Q>.4800$ and $C=0$. The integral representation gives $|J_2'|\le1$. For $|\eta-\pi|\le.05\pi$ the classical modulus is at most $.05j_{2,1}$ and the quantum loss at most $\phi(.05\pi)^2/4$. The signed gap therefore exceeds .20 uniformly, hence also for arbitrary positive mixtures with this support. A phase-depth error of magnitude $\delta$ costs at most $(2+1.05\pi)\delta$ additionally. Measured transmission masks, acceleration phases, finite pulse effects, scattering and counting error must fit the margin. A constant acceleration shared by both models contributes the same known harmonic phase, removable by demodulation.

The check evaluates the coefficients independently by free propagation of transverse momentum amplitudes. It Fourier-selects the middle grating and compares to the analytic formula.

## Sources

[Physics Commons PC-10939](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10939) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/546.json)

Background abstract — Testing spontaneous localization theories with matter-wave interferometry (https://arxiv.org/abs/1103.1236)
