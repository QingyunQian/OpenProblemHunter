# Passive slit scattering can excite a vibration without leaving a left–right record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**PC-014185 · Model result.** Recoil distinguishes different oscillator levels unless the incident state supplies coherence across the level spacing. In a reflection-symmetric static slit, a monochromatic incident beam can give a positive inelastic cross section with **identical** reduced vibrational states in the two mirror arms. Below the excitation threshold there is nonzero finite-angle diffraction with **zero** outgoing excitation. A coherent pair of incident energy bands in the very same device gives strictly distinguishable mirror vibrations even when the outgoing translational state is discarded. The distinction uses ordinary energy-conserving scattering, with no time-dependent slit force.

These are analytic examples for the entry point of the question. The apparatus below is a weak material mask with two finite bars, not an opaque infinite screen. I do not infer a laboratory outcome for unspecified surface forces or a thermodynamic limit of a solid.

## Model and control of the scattering calculation

Use units $\hbar=2M=1$ and vibration spacing one. Let $R=(x,y,z)$ be the center of mass, $u$ the dimensionless coordinate of one odd internal displacement mode, and $N$ its oscillator number. In particular $\phi_1(u)=\sqrt2 u\phi_0(u)$, $|\phi_0|^2=\pi^{-1/2}e^{-u^2}$. The time-independent Hamiltonian is
$$H=-\Delta_R+N+gV,\qquad
V={\bf1}_{1<|x+h(u)|<3}\,{\bf1}_{|y|<2}\,{\bf1}_{|z|<1/2},
\quad h(u)=\tfrac14\tanh u .$$
This is a localized interaction with a surface site displaced from the center of mass by an odd bounded mode profile. The two bars have clear gap two at zero displacement. The bounded profile models a finite excursion of the surface even in the tails. The slit support is treated as stationary with infinite recoil mass. Take $g>0$ sufficiently small. The interaction is not an internal scalar.

Here is why the Born terms used below certify exact statements. Restrict the free outgoing resolvent to the common support box $\Omega=[-4,4]\times[-2,2]\times[-1/2,1/2]$ on both sides. In internal channel $j$ its kernel up to sign is
$$
\frac{\exp(i\sqrt{E-j+i0}\,|R-R'|)}{4\pi |R-R'|}.
$$
The Schur bound is at most $C=\operatorname{diam}(\Omega)^2/2$ in every channel, hence also on their orthogonal sum. Multiplication by $V$ has norm one. For $gC<1$ the localized scattering equation for incident channel 0 and momentum $k$ is solved by a norm-convergent Neumann series about $e^{ik\cdot R}\phi_0$. Projecting its source onto an outgoing plane wave of momentum $k'$ and level $j$ gives
$$
T_{j0}=g\,\widehat V_{j0}(k'-k)+O(g^2).
$$
With unnormalized plane waves the remainder is bounded by $|\Omega|g^2C/(1-gC)$ by Cauchy–Schwarz. This includes all virtual closed channels. The outgoing coefficient follows by expanding the displayed kernel at large radius for the compact source. Only $|k'|^2=E-j>0$ propagates. In the energy and solid-angle representation the off-forward scattering kernel has in addition the common factor $-i\sqrt{|k'||k|}/(8\pi^2)$: each free spectral wave contributes $(2\pi)^{-3/2}\sqrt{|k|/2}$ at its own momentum and the energy-shell factor is $-2\pi i$. Only the common phase and strict positivity of the remaining weights are needed. We stay away from thresholds and the direct incident beam.

For $K=k'-k$ the first coefficient factors into
$$
\widehat V_{j0}(K)=D(K)\langle j|e^{i K_x h(u)}|0\rangle,
\quad
D(K)=2\int_1^3\cos(K_xx)\,dx
\int_{-2}^2\cos(K_yy)\,dy
\int_{-1/2}^{1/2}\cos(K_zz)\,dz.
$$
This follows by translating $x$ for fixed $u$. For the momenta below $D$ is strictly positive. The ground factor is real positive, and the first excited factor is purely imaginary with the sign of its imaginary part equal to the sign of $K_x$. Indeed its imaginary part is
$$
\sqrt2\int_{\mathbb R}u\,\sin(K_x h(u))\,|\phi_0(u)|^2\,du .
$$
The sign comes from both halves of the integral. A measurement of populations alone loses this phase information.

## Three operating regimes of one slit

Use incident wave packets in a small cone around $+z$, with nonnegative real angular envelopes even in $x$. The two detected cones are mirror patches centered on $(\pm\sqrt3/2,0,1/2)$, at 60 degrees. Let $I=[0.24,0.26]$. Take all cones to have Euclidean radius $1/100$ on the unit sphere. For incident energy in $I$ and elastic scattering, or in $I+1$ and scattering to $j=1$, the outgoing kinetic energy lies in $I$. The bounds $0.4<|K_x|<0.48$, $|K_y|<0.02$, $|K_z|<1.5$ hold throughout, with $K_x$ of the detected sign. Thus all three cosines in the bar integrals are positive, and $|K_x h|<0.12$. For the elastic and inelastic amplitudes in this window the leading terms have strictly positive magnitude. For any fixed nonzero packet profiles positive on the interiors these signs give nonvanishing integrated probabilities of order $g^2$ for sufficiently small $g$.

1. **Subgap.** Put the incident energy distribution in $I$. Both mirror arms are populated. The internal state after scattering, conditioned on either arm, is exactly $|0\rangle\langle0|$ because no other channel propagates. The force can have off-diagonal oscillator matrix elements even though asymptotic excitation is impossible.
2. **Inelastic but unmarked.** Use a packet in $I+1$. The outgoing excited probability in either cone is positive. The two open levels occupy disjoint outgoing kinetic-energy bands. After tracing translation the internal density is diagonal. Reflection of $x$ together with oscillator parity commutes with the full Hamiltonian and fixes the incident state. Hence the conditional densities on mirror cones are related by parity and are exactly equal. This conclusion holds more generally for any incident band of width less than the level spacing, or an energy-incoherent mixture of such reflection-even beams. It concerns internal-only distinguishability, not every possible joint measurement of recoil and vibration.
3. **A coherent path record.** Use an equal coherent sum of the two packets with identical translated energy profiles and the same angular envelope. The excited contribution from $I+1$ and the elastic contribution from $I$ now have identical *available* outgoing momenta. Write $f_j(e,\Omega')$ for the outgoing spectral amplitude with kinetic energy $e$ and direction $\Omega'$. The off-diagonal entry of the unnormalized internal density on the positive cone is
$$
 z_+=\int_I de\int_{\mathrm{cone}+}d\Omega'\,
 f_0(e,\Omega')\overline{f_1(e,\Omega')}.
$$
There is no contribution at kinetic energy in $I+1$ since an excited outgoing wave there would require incident energy in $I+2$. With zero relative incident phase, the leading integrand on $I$ is negative imaginary of strict magnitude on a set of positive measure by the sign calculation above. Thus $z_+=-i c g^2+O(g^3)$ for some $c>0$. The uniform resolvent estimate controls the integrated error. By exact parity $z_-=-z_+$, while the two traces are equal to $P=p_0 g^2+O(g^3)$ with $p_0>0$. Only two levels are open. The conditional trace distance is exactly $2|z_+|/P$ and has a strictly positive weak-mask limit. A vibration quadrature sensitive to the imaginary coherence, with a phase reference to the incident beat, distinguishes these arms. Randomizing the relative incident phase erases the off-diagonal entry.

The comparison keeps the slit fixed and changes incident spectral coherence. It separates the cross section for exciting a mode from the information about direction contained in that mode alone. The spectral overlap is necessary here and the explicit odd displacement makes it sufficient in the third regime. Multiple degenerate internal modes, a fluctuating surface or a joint recoil measurement can change the conclusion.

## Context

[Henkel and Folman](https://doi.org/10.1103/PhysRevA.110.042221) motivate the passive-splitting question with phonon states in an active force protocol. Earlier work on [single-slit scattering with internal structure](https://doi.org/10.1088/1367-2630/17/1/013046) treats internal motion in aperture scattering. The result here is the comparison of the two **conditioned reduced density matrices** in three spectral regimes with a controlled scattering remainder.
