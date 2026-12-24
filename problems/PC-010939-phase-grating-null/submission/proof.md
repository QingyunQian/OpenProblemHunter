# A phase-cycled classical zero with a uniform ten-megadalton wave margin

A common-clock pulsed Talbot–Lau test with fixed phase depth and mass-induced recoil spread.

At common pulse spacing and phase depth the choice of the first classical Bessel zero at half Talbot time gives a normalized wave-minus-classical margin above .20 across five percent recoil spread. The margin excludes uncorrected velocity-dependent inertial phases and dwell times.

## Signal extraction

Use period $d$, $k=2\pi/d$, equal free intervals $T$ and recoil parameter $\eta=\hbar k^2T/M$. Use thin first and last masks with nonzero first *intensity* Fourier coefficients and central amplitude $\exp[i\phi\cos(kx)]$. Translate the three grating phases independently and take the complex Fourier coefficient of the total transmitted counts at joint indices $(1,-2,1)$, or their simultaneous negatives. Normalize by the two measured outer intensity coefficients and incident flux. Uniform random independent phase tags avoid aliasing. This requires stable incident flux or a separate monitor. It does not divide by counts conditional on a particular phase.

To see why the source cancels, propagate the final $e^{ikx}$ harmonic backwards through a free interval. Its Weyl symbol becomes $e^{ik(x+pT/M)}$. The middle phase gate multiplies this symbol by the product of its amplitude and conjugate at displacements $\pm\hbar kT/(2M)$, giving $\exp[-2i\phi\sin(kx)\sin(\eta/2)]$ up to the shift convention. This follows directly by evaluating the position kernel of the translation. Taking the middle index $-2$ reverses the spatial wavevector. The next backward free shear cancels the momentum term. The first gate therefore acts by intensity only and the first index leaves the identity. For classical particles the same steps use the impulse $-\hbar k\phi\sin(kx)$, giving the same formula with $2\sin(\eta/2)$ replaced by $\eta$.

The even index makes the sign immaterial. The two coefficients are

$$Q=J_2(2\phi\sin(\eta/2)),\qquad C=J_2(\phi\eta).$$

The model assumes the phase tag affects no other part of propagation, paraxial free motion, fixed calibrated $\phi$ and the same pulse intervals across all particles.

## A robust setting

Use $\eta_0=\pi$ and $\phi=j_{2,1}/\pi$ with the first positive zero $j_{2,1}$ of $J_2$. At $M=10^7$ u and $d=100$ nm this gives $T=Md^2/(2h)$ about .1253 seconds per interval. The nominal values are $Q>.4800$ and $C=0$. The integral representation gives $|J_2'|\le1$. For $|\eta-\pi|\le.05\pi$ the classical modulus is at most $.05j_{2,1}$ and the quantum loss at most $\phi(.05\pi)^2/4$. The signed gap therefore exceeds .20 uniformly, hence also for arbitrary positive mixtures with this support. A phase-depth error of magnitude $\delta$ costs at most $(2+1.05\pi)\delta$ additionally. Measured transmission masks, acceleration phases, finite pulse effects, scattering and counting error must fit the margin. A known acceleration phase can be removed globally only for common flight times.

The check evaluates the coefficients independently by free propagation of transverse momentum amplitudes. It Fourier-selects the middle grating and compares to the analytic formula.

## Sources

[Physics Commons PC-10939](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10939) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/546.json)

Background abstract — Testing spontaneous localization theories with matter-wave interferometry (https://arxiv.org/abs/1103.1236)

## Prior coefficients and the common-clock requirement

[Hornberger et al., New J. Phys. 11, 043032 (2009)](https://doi.org/10.1088/1367-2630/11/4/043032), Eqs. (37)–(38) of the published article, give the phase-grating Talbot–Lau coefficients. In their conventions $\phi_0=2\phi$ and $\pi\xi=\eta/2$. Even index two removes the sign. The choice $\phi=j_{2,1}/\pi$ and the uniform margin about the resulting classical zero are the proposed operating point and error analysis.

All particles now have identical pulse separations $T$ and calibrated phase depth. Recoil spread may arise from mass spread in a pulsed setup, subject also to the separate bound on phase depth. With acceleration $a$, demodulation removes a common phase $kaT^2$. For time errors $|\Delta T|\le h$ its residual magnitude is at most $|ka|(2Th+h^2)$, irrespective of recoil. A normalized Fourier coefficient of modulus at most one can change by up to this amount. The difference of two coefficients can therefore lose twice this allowance. For a continuous beam, $T$ varies with speed and a continuous interaction also changes $\phi$ with dwell time. The five-percent recoil margin by itself gives no velocity-averaged guarantee.
