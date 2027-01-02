# Which signal fails first at a driven antinode?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider a bubble prepared with ambient radius $R_0=3\,\mu{\rm m}$ containing a monatomic residual gas at equilibrium with water vapour mechanically. The water at 293.15 K has 5% of air saturation. The question here is a pulse experiment at **fixed inventory**. Prepare the radius, step to the pressure, allow radial and shape transients to settle and measure the small-displacement restoring force and distortion before appreciable gas exchange. Use a fresh preparation for each step as necessary. The initial gas pressure is fixed below. The 5% specifies an external bath, not a Henry-law calculation of $R_0$. This protocol requires separated relaxation and inventory times. There is no diffusion law or mass selection implicit in the calculation.

I take the operational upper drive of a near-spherical, trapped periodic collapse to be the first failure of either positive averaged stiffness or a shape tolerance, also terminating at a growing free shape mode. I give several tolerances and an acceleration-deletion test. The distinction matters since irreversible loss of light at large amplitude cannot be calculated using a linear interface model alone.

## A way to vary confinement at fixed radial orbit

Take an ideal water resonator with three orthogonal standing waves of equal fundamental amplitude and two second harmonics driven in phase opposition. With $\tau=\omega t$, $\omega=2\pi(26500\,{\rm Hz})$, $k=\omega/c$, set

$$
p_\infty=P_0-P_a\left[
\cos\tau\,\frac{\cos kx+\cos ky+\cos kz}{3}
+b\sin(2\tau)(\cos 2kx-\cos 2ky)\right].
$$

These are Helmholtz modes at their respective frequencies (for instance in a cube of side $2\pi/k$ centered at the origin with zero normal derivative). Compensate gravity and ignore streaming. The second harmonic has zero value and gradient at the center. Its trace-free curvature is nonzero. To first order in displacement the center orbit can be used unchanged. Put $I=\langle V\cos\tau\rangle/\langle V\rangle$, $J=\langle V\sin 2\tau\rangle/\langle V\rangle$ with $V=4\pi R^3/3$. The point monopole force $-\langle V\nabla p_\infty\rangle$ has restoring eigenvalues

$$
\frac{P_a k^2\langle V\rangle}{3}(I+12bJ,\ I-12bJ,\ I).
$$

Thus in the slow, positive-mobility translation model the trapping margin is $D=I-12|bJ|$. An in situ test uses a weak offset and the sign of the drift, with the weak axis interchanged by $b\mapsto-b$. The criterion applies even where a test based only on the fundamental would predict stability. At $J=0$ simply use $I$. This is linear onset, so the observation need not wait for full escape.

## One dynamical closure for both tests

In SI use $\rho=998$, $c=1482$, $\nu=10^{-6}$, $\sigma=0.0728$, $P_0=101325$, $p_v=2330$, $h=R_0/8.86$, $\kappa=5/3$. Use a Keller–Miksis closure with the drive at the center. Write $v=\dot R$,

$$
p_g=(P_0-p_v+2\sigma/R_0)\left(\frac{R_0^3-h^3}{R^3-h^3}\right)^\kappa,\quad
p=p_g+p_v-2\sigma/R-4\rho\nu v/R-P_0+P_a\cos\tau ,
$$
$$
(1-v/c)R\dot v+\tfrac32(1-v/(3c))v^2
=(1+v/c)p/\rho+R\dot p/(\rho c).
$$

The viscous derivative contributes $4\nu/c$ to the coefficient of $\dot v$ on the left. No fitted collapse phases are used.

Use the boundary-layer shape equations of [Brenner, Hilgenfeldt and Lohse](https://ris.utwente.nl/ws/files/6684678/single-bubble_sonoluminescence.pdf), Eqs. (59)–(63), with the indicated explicit thickness interpolation. In each unit-normalized real spherical harmonic of degree $l\ge2$,

$$
\ddot a=A_l a-B_l\dot a+f,\quad u=(1+2\min(\sqrt{\nu/\omega}/R,1/(2l)))^{-1},\quad g=(l-1)(l+1)(l+2),
$$
$$
d_l=\frac{2\nu}{R^2}[-g+l(l+2)^2u],\quad B_l=3v/R+d_l,
$$
$$
A_l=(l-1)\dot v/R-\frac{g\sigma}{\rho R^3}
+\frac{2\nu v}{R^3}[-g+l(l-1)(l+2)u].
$$

For the stochastic part let $f$ be independent white acceleration with intensity $2d_l k_BT(l+1)/(\rho R^3)$, a local thermal-bath prescription. Only the dissipative part $d_l$ enters. For a static radius the oscillator mass is $\rho R^3/(l+1)$ and this prescription gives $\langle a^2\rangle=k_BT/[(l-1)(l+2)\sigma]$. For the dynamic solution evolve the two-by-two covariance by $\dot C=MC+CM^T+Q$, $M=((0,1),(A_l,-B_l))$, $Q_{22}$ equal to the intensity and other entries zero. A noise multiplier $\lambda$ acts on the standard deviation.

**Direct coherent drive.** The imposed pressure near the origin has an anisotropic term $2bP_a k^2 r^2 Y\sin 2\tau$ with $Y=\hat x^2-\hat y^2$. In the local potential-flow approximation the incident potential is $C_i r^2Y$, $C_i=bP_a k^2\cos(2\tau)/(\rho\omega)$. For a regular incident degree $l$ add the decaying potential proportional to $r^{-l-1}$. Eliminating it with the linear kinematic condition $\partial_r\psi(R)=\dot a+2va/R$ gives
$$
(l+1)\psi(R)=(2l+1) C_i R^l-R\dot a-2va.
$$
Taking the material derivative of the surface potential in Bernoulli's condition adds $(2l+1)R^{-1}d(C_i R^l)/dt$ to the inviscid shape equation. Thus for $l=2$ the coherent response $b a_f Y$ uses
$$
f_{\rm unit}=10 P_a k^2[(v/\omega)\cos2\tau-R\sin2\tau]/\rho .
$$
I add the viscous corrections to the homogeneous coefficients and keep inviscid incident forcing. A prescribed-pressure term alone would miss the $v$ term. Spherical feedback, higher multipoles of the imposed field, radiation corrections to the shape equation and corrections to the point force are neglected. The isotropic fundamental has no quadrupole. Here $kR$ is below 0.004.

The maximum over angle of the pointwise RMS, then over phase, is
$$
S=\max_t\frac{1}{R}\left[\lambda^2\sum_{l=2}^N\frac{2l+1}{4\pi}(C_l)_{11}+b^2a_f^2\right]^{1/2}.
$$
This follows from the addition theorem and $\max|Y|=1$. It is not the expected spatial maximum of a random surface. Use the first $S\ge\eta$ in a scan starting at $P_a/P_0=1.240$. The two-by-two homogeneous propagators over a period give a separate instability test. No extrapolation of a cycle eigenvalue into a transient gain is required.

## Numerical decision

[Pressure scans and refinements](../check.txt) use the same radial orbit in both columns. Entries are adjacent sampled values of $P_a/P_0$ bracketing the first observed crossings, with $\lambda=1$.

| event | $b=0.068$ | $b=0.0625$ |
|---|---:|---:|
| $D=0$ | 1.2626–1.2628 | 1.3015–1.3020 |
| $S=0.025$ | 1.269–1.270 | 1.269–1.270 |
| $S=0.05$ | 1.283–1.284 | 1.2830–1.2832 |
| $S=0.10$ | 1.296–1.297 | 1.2966–1.2968 |
| first | positional | shape |

Entries beyond first loss are conditional continuations with the bubble held on center. For instance at 1.283 in the weaker harmonic field, $I=0.59130$, $J=0.76462$, $D=0.01783$, $R_{\min}=0.5391\,\mu{\rm m}$, and $S=0.04963$. The dominant thermal degree is two. The peak is at cycle fraction 0.436 versus 0.2355 for the radius minimum. The relative RMS up to the first rebound maximum is only about 0.0055. The strongest distortion develops later in the afterbounces.

In the 0.0625 scan deleting $(l-1)\max(\dot v,0)/R$ **only from the shape coefficient**, leaving the drive, orbit, compression, noise and force unchanged, keeps $S<0.003$ throughout. This tests the role of destabilizing acceleration across the whole cycle. It does not localize all growth to one rebound. The largest retained free multiplier in the unmodified coarse scan is below $2\,10^{-5}$. This is transient acceleration-assisted loss of sphericity on a repeatedly seeded orbit. A positive Floquet exponent is unnecessary.

For a noise check write $U=\max_t\sqrt{\mathrm{var}}/R$ at unit noise, $F=\max_t |a_f|/R$. Then $\max(\lambda U,|b|F)\le S\le\sqrt{(\lambda U)^2+b^2 F^2}$. At half noise the 5% onset is confined by those bounds to 1.292–1.296 for 0.0625 and 1.291–1.295 for 0.068. At double noise it lies in 1.270–1.271 for both. The ordering at 5% survives these changes.

## Verification and reach

The shell scripts scan in 0.001 steps then reduce the time step parameter from 0.05 to 0.025, increase settling from 7 radial and 3 coupled periods to 12 and 6, and separately extend the cutoff from 8 to 12 at step parameter 0.045. Both refinements yield the four narrow intervals in the table. The variable RK4 step resolves the shortest of radial, hard-core, capillary, viscous and driving time scales as implemented in the published source. A second update uses half noise injections on either side of a deterministic step, storing triangular covariance factors. It reproduces both refined 0.0625 shape brackets. Direct covariance stepping can lose positivity in other regimes. Both solvers share the orbit and shape coefficients. The scan is a convergence check, not a rigorous exclusion of sub-grid resonances.

[Urteaga et al.](https://pubmed.ncbi.nlm.nih.gov/19045640/) already compare shape and positional extinction paths. The prediction here concerns changing one trace-free acoustic curvature at the same central pressure history. The leading compressibility approximation is a significant physical uncertainty (peak wall Mach number around 0.45 at the 5% point and about 0.59 at the later trapping point). The tabulated resolution measures numerical sensitivity within this specified model. In an experiment measure $R(t)$ and the harmonic curvatures separately and compare the direction of drift and the phase of the shape signal on the same pulses. Long equilibration, chemical changes, shell contamination and optical quenching can give other limits. No identification of an RMS threshold with irreversible breakup is needed for this two-threshold prediction.
