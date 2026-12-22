# Long-wave Drude instability and conditional drag coefficients in matched conventions

Qingyun Qian and Huai-Ming Yu

## Prescription and microscopic normalization

Work in SI units, $v>0$ along $x$, $a>0$ fixed, with linear local response, adiabatic steady driving, no recoil and no prescribed internal pumping. For the stationary plate calculation expand at fixed lateral Fourier cutoffs, then extend the annulus to the whole plane. The order matters as shown below. Write $\rho=1/\sigma$ for dc resistivity. Assume strictly positive Drude relaxation, a stable dressed particle with no zero-frequency pole, and independent incoming oscillator reservoirs in their ground states in their own rest frames. Use retarded convention $e^{-i\omega t}$. Positive quantities below denote drag magnitudes.

Here is a microscopic realization and a way to compare its normalization to fluctuational electrodynamics. For each bath coordinate $Q$ choose continuum oscillator coefficients $C_\nu$ in $Q=\int_0^\infty(C_\nu b_\nu+\mathrm{h.c.})d\nu$ with $C_\nu C_\nu^\dagger=\hbar\,\operatorname{Im}G(\nu)/\pi$, using the Hermitian dissipative part. The retarded commutator gives $G$ by dispersion up to real instantaneous terms. For a bulk dielectric this construction can be applied to the polarization with density $\epsilon_0\operatorname{Im}\epsilon$ per volume. Solving Maxwell's linear equations gives the outgoing and evanescent baths: the resolvent identity $\operatorname{Im}G=-G\operatorname{Im}(G^{-1})G^\dagger$ propagates these sources, including an outgoing vacuum port. A Drude zero-frequency coordinate may be infrared regularized before forming the field, removing the regulator at fixed positive frequencies. This is an oscillator microscopic realization of a specified response, not an ab initio band calculation.

A bilinear exchange with harmonic time factor at frequency $K v$ creates two excitations with positive frequencies $\omega,\omega'=Kv-\omega$. The golden-rule factor is $2\pi/\hbar^2$ with a frequency delta function. Multiplying the two spectral weights gives $4\,d\omega/(2\pi)$ times their dissipative parts contracted with the squared transfer amplitude. For linear systems the full transfer is used: solve $Q_i=Q_i^{\rm in}+G_i\sum_j V_{ij}Q_j$ and insert the resulting force at the receiving port. Equivalently the outgoing oscillator amplitude differs from the incoming one by $i\sqrt{2\pi}\,C^\dagger$ times the Fourier force divided by $\hbar$ in unitary Fourier normalization. Only creation operators in this term contribute to outgoing occupation in vacuum. This gives the same pair factor with the retarded multiple-scattering series summed, without assuming weak feedback. In macroscopic language the unsymmetrized incoming noise is $2\hbar\Theta(\omega)\operatorname{Im}G(\omega)$ and the opposite signs of Doppler-shifted frequencies select exactly that interval. No particle equilibrium fluctuation relation is imposed on the moving dressed particle.

Count each unordered pair once. Momentum transfer is $\hbar K$ and the heat deposited in the two ports is $\hbar\omega$ and $\hbar\omega'$. Therefore the sum of the heat currents is exactly $v$ times the drag at this nonrelativistic order, including emission to vacuum. In a product of linear low-frequency losses each receives half by the symmetry of $\omega(Kv-\omega)$.

## Two plates under a stationary-sector hypothesis

The plate coefficient is conditional. We assume a stationary retarded solution for the retained modes at each sufficiently small speed, with a well-defined Drude field and current sector. We have not established stability for every retained wave vector. The infrared instability result does not use this assumption.

For each polarization use the evanescent surface response $r$ (Fresnel reflection), propagation $e^{-\kappa a}$ and the geometric series of round trips. With $k=|\mathbf k|$, $K=k_x>0$, $\kappa=\sqrt{k^2-\omega^2/c^2}$, the resulting leading-order integrand for stress is
$$
\hbar\int_{K>0}\frac{d^2k}{(2\pi)^2}K\int_0^{Kv}\frac{d\omega}{2\pi}
\frac{4e^{-2\kappa a}r_I(\omega)r_I(\omega')}{|1-e^{-2\kappa a}r(\omega)r(\omega')^*|^2}.
$$
The two ports are distinct. There is no extra factor of two for negative $K$. The evanescent transmission normalization is also the small-velocity limit of the scattering formula in the cited plate reference. The propagation is evanescent throughout. Polarization mixing amplitudes are $O(v/c)$ at fixed direction and contribute quadratically to transmission, multiplying two losses. Rest-frame wavevector differences enter at relative order $v^2/c^2$.

With $\epsilon=1+i\sigma/(\epsilon_0\omega)+O(1)$, put $k_m=\sqrt{k^2-\epsilon\omega^2/c^2}$ with positive real part. Expanding $(\epsilon\kappa-k_m)/(\epsilon\kappa+k_m)$ and $(\kappa-k_m)/(\kappa+k_m)$ gives static values $1,0$ and loss slopes $2\epsilon_0\rho,\ \mu_0\sigma/(4k^2)$ respectively. At fixed conductivity the TE term survives the velocity expansion. The integral of the two frequencies is $(Kv)^3/6$, and the half-plane fourth angular moment is $3\pi/8$. Thus
$$
\frac{\tau}{\hbar v^3}\ \longrightarrow\
\frac1{32\pi^2}\left[(2\epsilon_0\rho)^2\frac{120\zeta(5)}{(2a)^6}
+\left(\frac{\mu_0\sigma}{4}\right)^2\frac1{(2a)^2}\right].
$$
Here $e^{-u}/(1-e^{-u})^2=\sum_{m\ge1}me^{-mu}$. Single traversal replaces $\zeta(5)$ by 1. Taking the electrostatic approximation first removes TE. These changes persist when those approximations are made, independently of microscopic versus macroscopic language.

Fix $0<k_{\min}\le k\le k_{\max}$. The steady input-output formula assumes stability of the retarded evolution, also outside the anomalous interval. It cannot be inferred from the static scattering denominators. The unpinned Drude polarization has a free displacement coordinate. For example, regularize its response by replacing $-\omega^2-i\nu\omega$ with $\Omega_p^2-\omega^2-i\nu\omega$ in the oscillator denominator, where $\Omega_p$ here is a pinning frequency. Prescribe the unpinned retarded response by taking $\Omega_p\downarrow0$ at each positive rest frequency, before the $v$ expansion. Take endpoint values by one-sided limits. Use only physical fields, charge and currents, factoring out static displacements invisible to them. We require the resulting stationary sector to exist. This is a prescription for the kernel, with no assertion of convergence of stationary states of pinned systems.

Now set $\omega=sKv$, $0<s<1$. On this compact annulus the two Drude Fresnel expansions at zero frequency have bounded remainders (multiply the TM numerator and denominator by $1/\epsilon$). The TE static round-trip denominator is one and the TM one is bounded below by $1-e^{-2ak_{\min}}$. Thus the expansion of the kernel is uniform at fixed cutoffs including the endpoint limits. Only after extracting the coefficient do we integrate down to zero and up to infinity, using radial behavior $O(k^3)$ and $O(k)$ at zero and exponential decay at infinity. No uniform stability in $k_{\min}$ or infinite-system steady stress follows. See the [normalization audit](matching.md).

## An obstruction if infinite extent is imposed first

Consider fully retarded Maxwell theory of two local Drude half-spaces at velocities $\pm u e_x$, $0<u<c$ (relative speed $2u+O(u^3/c^2)$ for small $u$). Take a real wavevector $q e_x$ with $q>0$ and lab frequency $isq$ for $0\le s\le c$. There is no polarization mixing along this direction. In one material rest frame
$$
\Omega=\gamma_u q(is-u),\quad k'=\gamma_u q(1-ius/c^2),\qquad
\gamma_u=(1-u^2/c^2)^{-1/2}.
$$
The other frame gives $-\overline\Omega,\overline{k'}$. The vacuum decay $\kappa=q\sqrt{1+s^2/c^2}$ is invariant and the tangential electric component $E_x$ is unchanged by either boost. Thus the tangential reflection coefficients are conjugate, including the common sign change between TM polarization and tangential amplitudes. Define
$$
m=\sqrt{\kappa^2-(\epsilon(\Omega)-1)\Omega^2/c^2},\quad
Z=m/(\epsilon(\Omega)\kappa),\quad r=(1-Z)/(1+Z)
$$
with positive real decay into the metal. Propagating through the gap and back gives the exact TM dispersion $|r|^2=\exp(2\kappa a)$. A root is a source-free field decaying into both half-spaces.

Put $w=\gamma_u(s+iu)$ so $\Omega=iqw$. Uniformly on this closed interval of $s$ for fixed $u>0$, the Drude law gives
$$
\epsilon=1+\sigma/(\epsilon_0 q w)+O(1),\qquad
Z=\frac{\epsilon_0\sqrt{\mu_0\sigma}}{\sigma\sqrt{1+s^2/c^2}}\,
q^{1/2}w^{3/2}+O(q^{3/2}).
$$
Indeed $m^2=\mu_0\sigma q w+O(q^2)$ and the chosen root stays continuous. At $s=0$ the leading phase of $Z$ is $3\pi/4$. At $s=c$ it is below $3\pi/8$. Since $|r|^2-1=-4\operatorname{Re}Z/|1+Z|^2$ whereas the gap penalty is only $O(q)$, the residual changes sign for small enough $q$. The intermediate value theorem gives a growing mode. The leading root is at $s=u/\sqrt3$ and is simple because the real part of $(s+iu)^{3/2}$ has positive derivative there. The expansion is differentiable locally in $s$ by the analytic Drude formula. Thus the growth rate is $q(u/\sqrt3+o(1))$ at fixed $u$.

The root persists under sufficiently small angular changes for each such $q$ by analytic continuation of the simple dispersion zero. The TE denominator is nonzero there since $|(\kappa-m)/(\kappa+m)|<1$ at imaginary lab frequency. This does not require preparing a mode on a measure-zero angular set. It is a skin-depth effect absent if one replaces $m$ and $\kappa$ by $q$ before taking the long-wave limit. A steady vacuum-input force in this unregulated infinite model would require suppressing the instability. A feedback law acting on fields is a different physical prescription from fixing velocities. Work can enter growing fields in the unstable regime.

## Damped dipole

Take bare scalar inverse response $\alpha_0^{-1}(1-\Omega^2/\omega_0^2-i\gamma\Omega/\omega_0^2)$, $\eta=\gamma/(\alpha_0\omega_0^2)>0$. The vacuum reaction adds $-i\Omega^3/(6\pi\epsilon_0 c^3)$ to the low-frequency inverse, with real free shifts absorbed. Use a causal ultraviolet completion of this expansion. The retarded scattered electric Green tensor integrated at Doppler frequencies is also subtracted. Its static limit gives dressed entries
$$
U=(\alpha_0^{-1}-1/(32\pi\epsilon_0 a^3))^{-1},\qquad
W=(\alpha_0^{-1}-1/(16\pi\epsilon_0 a^3))^{-1}.
$$
Assume positive static denominators. Let $D=\mathrm{diag}(U,U,W)$. The full dipole spectrum is the dressed susceptibility times the **sum** of the incoming intrinsic, vacuum and surface spectra times the adjoint susceptibility. The surface step function is at its own frequency. Adding a second independent bath for the imaginary part of the dressed response would double count it.

The surface loss per $d^2k/(2\pi)^2$ at first order in frequency is
$\rho k e^{-2ka}ww^\dagger$ with $w=(\widehat k_x,\widehat k_y,i)$, by the electrostatic field gradient and the TM slope. The intrinsic port has slope $\eta I$ and zero parallel wave number. The vacuum has cubic loss, so surface–vacuum pairs enter beyond cubic order. Retardation in the electric TE Green tensor carries an extra frequency squared. At fixed gap, inserting $D$ in the pair vertex suffices for the cubic coefficient. Integration over $\omega$ and reflection of all in-plane vectors to extend to the full plane give $\hbar v^3/(6\pi)$ times the fourth moment of total parallel wave number. Surface–surface pairs have another factor $1/2$ because their ports are drawn from the same continuum. Their amplitude is $w^\top D w'=U\cos\phi-W$, with the transpose appropriate to pair creation. For the intrinsic pair the contraction is $\eta(U^2+W^2)$.

Define $R_j=\rho(j+2)!/[2\pi(2a)^{j+3}]$. Then the force magnitude divided by $\hbar v^3$ tends to
$$
\frac{3}{48\pi}\left\{
\eta(U^2+W^2)R_4+\frac12\left[
(2R_4R_0+2R_2^2)(U^2/2+W^2)
-8UW R_3R_1+4R_2^2(3U^2/8+W^2/2)
\right]\right\}.
$$
Indeed average the fourth power first over global orientation, giving $3(k^2+l^2+2kl\cos\phi)^2/8$, then integrate the relative angle. The apparent negative term is interference inside a squared amplitude. In weak static dressing the two surface contributions give $(63-45)\rho^2\alpha_0^2/[\pi^3(2a)^{10}]$ as in Quantum Rolling Friction. The intrinsic term has power $a^{-7}$ before dressing. A bare radiation-only loss paired with one surface gives the familiar higher power $v^5$, but omitting the induced two-surface process changes the model. Fixed resonant absorption alone requires $k$ of order $\omega_0/v$ and is exponentially suppressed. None of these zero-temperature stationary linear bath models supplies a linear drag term.

## Sources

- [PC-6219](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6219)
- [The Reality of Casimir Friction](https://arxiv.org/abs/1508.00626)
- [Plate kinematics and polarizations, Eq. 22](https://juser.fz-juelich.de/record/2765/files/PhysRevB.78.155437.pdf)
- [Failure of local thermal equilibrium](https://arxiv.org/abs/1604.06405)
- [Quantum Rolling Friction, Eqs. 5–6](https://arxiv.org/abs/1809.05915)
- [Microscopic Quantum Friction](https://arxiv.org/abs/2601.13265)
- [Steady-state spectrum tensor](https://doi.org/10.1088/1742-5468/ae69ba)
- [Stable-to-unstable transition in quantum friction](https://arxiv.org/abs/2402.09074)
