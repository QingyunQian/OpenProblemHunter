# Dielectric-dependent cooling and drift of a 100 nm Janus sphere in a volume calculation

At fixed optical response and mass both cooling time and drift scale exactly with total heat capacity. Changing the response alters both the integrated power and the signed angular moment. The two need not change in proportion.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10022#issuecomment-8117317303) suggested the lossless control and comparison with [Milton et al.](https://arxiv.org/abs/2405.15061), [the 100 nm estimate](https://arxiv.org/abs/2501.17793) and [Reid et al.](https://arxiv.org/abs/1708.01985).

For the material prescription below I estimate an axial drift of **about −1.2 nm/s** toward the dielectric, after about two seconds. The 300 K photon bath then changes that speed on a much longer scale. This is a numerical benchmark for an initially nonrotating, isothermal sphere in vacuum. I compute the mean force and the associated deterministic drift, not an individual stochastic velocity. A rotating ensemble needs orientation averaging.

## Inputs

Take radius $a=10^{-7}$ m, volume $V$, positive $z$ in the gold half. Use $\epsilon=1+\chi$ with angular frequencies in SI and time dependence $e^{-i\omega t}$:
$$
 \chi_+=-\frac{(1.37\,10^{16})^2}{\omega(\omega+i4.1\,10^{13})},\qquad
 \chi_-=\frac{1.7}{1-y^2-0.8iy},\quad y=\omega/(1.5\,10^{14}).
$$
This specifies a Drude gold and a broad polar dielectric. Use constant densities 19300 and 2200 kg per cubic metre, specific heats 129 and 730 J/(kg K), respectively. Thus $M=V(19300+2200)/2$ and $C=V(19300\cdot129+2200\cdot730)/2$. These are benchmark inputs, not a claim for a unique experimental dielectric. The inductive length $c/\omega_p$ is about 22 nm, appreciably below the radius. Replacing the internal electric field by the incident wave is not justified.

## Same optical response for both moments

For outgoing direction $\hat n$ use the unpolarized absorption cross section $A$ of a plane wave incident with wave vector $-k\hat n$, $k=\omega/c$. This sign follows from reciprocity. Directional Kirchhoff emission gives $B_\omega(T)A$, with the two-polarization blackbody radiance $B_\omega=\hbar\omega^3n_B/(4\pi^3 c^2)$. At equilibrium the full force vanishes including scattered incident light. With fixed response, subtract the outgoing equilibrium radiance alone for the temperature-dependent change. Define $A_j=\langle n_z^j A\rangle_{\hat n}$. Then
$$
 P=4\pi\int\Delta B_\omega A_0\,d\omega,\qquad
 F_z=-\frac{4\pi}c\int\Delta B_\omega A_1\,d\omega,\qquad
 \Delta B_\omega=B_\omega(T)-B_\omega(300).
$$
This guarantees $|cF_z|\le P$. In the comoving frame, neglecting terms quadratic in speed,
$$
 t(T)=\int_T^{600}\frac C{P(s)}\,ds,\qquad
 v(T)=\int_T^{600}\frac{C F_z(s)}{M P(s)}\,ds
$$
up to the drag correction bounded below. The change in rest mass is negligible ($300C/(Mc^2)$). This avoids estimating a cooling time and multiplying it by the initial force.

## Discrete Maxwell calculation

The script uses a cubic staggered grid of directed electric bonds. Polarization $p=P_{\rm el}/\epsilon_0$ solves the volume equation
$$
 (\chi^{-1}-G)p=E_{\rm inc},\qquad
 G=(k^2 I+\nabla\nabla)\frac{e^{ikr}}{4\pi r}
$$
where the tensor denotes convolution including the longitudinal contact term. The matrix is inverted, retaining repeated scattering within and between the hemispheres. For unit incident field and spacing $h$, the two checks on each solve are
$$
 A=k h^3\sum_e[-\operatorname{Im}\chi_e^{-1}]|p_e|^2,\qquad
 A_{\rm ext}=k h^3\operatorname{Im}\sum_e E_e^*p_e.
$$
The first is dissipated power divided by incident flux, the second the optical theorem.

* Assign the material at each bond midpoint inside the sphere. Normalize total bond count times $h^3/3$ to $V$. An interface offset of a quarter grid step avoids ambiguous assignments. Fourfold rotation splits the solve into four discrete angular sectors, with signed components rotating with the bonds. The incident transform has factor $1/\sqrt4$ so quadratic sums add without an extra multiplicity.
* Split $G=G(0)+[G(k)-G(0)]$. For the singular part use the negative lattice longitudinal projector on an auxiliary 72-cell-per-side grid. The symbol is $-d_i d_j/\sum d_l^2$ with $d_j=2\sin(\xi_j/2)$ and the half-bond phases in the inverse transform. Use $-I/3$ at the zero cell. This gives the cubic self term, keeps the static quadratic form nonpositive and lets discrete loop currents have zero longitudinal cost. The finite auxiliary box approximates the infinite static kernel. It does not periodize the radiation term.
* For the residual use free-space midpoint tensor weights off-site. On-site the equal-volume ball average gives the retained terms $(kb)^2/3+i(kh)^3/(6\pi)$ with $4\pi b^3/3=h^3$, by integrating the isotropic part $2k^2e^{ikr}/(12\pi r)$. This is a low-cell-size expansion, not an expansion in material susceptibility.
* Average the two transverse polarizations and two azimuths $0,\pi/4$ (the leading fourfold grid anisotropy cancels), with Gauss–Legendre integration in $\cos\theta$ and $\hbar\omega/(600 k_B)$. The continuum sphere has no azimuthal dependence. An initial unfiltered point-dipole check had large mesh dependence. I use only the staggered solves for the estimates.

## Numerical results and sensitivity

| nominal steps per radius | $P(600)$ in pW | $F_z(600)$ in $10^{-25}$ N | $v(300.3)$ in nm/s |
|---:|---:|---:|---:|
|3|28.88|−9.28|−1.14|
|4|25.78|−8.79|−1.23|
|5|26.49|−8.48|−1.17|
|6|26.79|−8.70|−1.18|
|7|26.05|−8.46|−1.19|

At resolution 7, times to 330.27, 303.297 and 300.3 K are about 0.425, 1.04 and 1.76 s, with velocities −1.120, −1.187 and −1.194 nm/s. At 5, changing the integration orders from (32,4) to (56,6), upper spectral cutoff from 24 to 30 and temperature count from 501 to 2001 changes the speed by about 0.2%. Reversing the grid offset with (40,6) gives −1.22 nm/s. I report the scale to about ten percent, an empirical mesh sensitivity, not a certified continuum error. Remaining systematics include the static auxiliary box, curved interface and finite-cell approximation at a metal boundary. All sampled absorption and scattering averages are nonnegative. The [full output](trace/check.txt) includes the extinction check and temperature integration.

## Material dependence and previous results

Keep density and heat capacity fixed and replace only the dielectric susceptibility by real 1.5. [Calculation](lossless.py), [output](lossless.txt), with frequency and polar orders 36 and 4, offset .25 and 2001 temperatures.

|steps per radius|initial power, pW|initial force, $10^{-25}$ N|seconds to 300.3 K|final nm/s|
|---|---|---|---|---|
|3|2.271|.280|25.85|+.189|
|4|2.401|.715|24.60|+.577|
|5|2.455|1.096|24.04|+.942|
|6|2.494|.957|23.65|+.793|
|7|2.505|1.272|23.61|+1.079|

The last cooling times differ by .04 s but the velocities differ by .286 nm/s. A converged continuum recoil magnitude or sign cannot be inferred for that control. In a lossless dielectric the local absorption weight $-\Im(1/\chi)$ vanishes. Induced fields still screen the gold, whereas a lossy polar resonance can also radiate from the other half. The angular first moment is a small signed difference. The power uses the positive sum. The velocity integrates their ratio, so a change of sign in this model comparison violates no energy bound.

[Milton et al., Sec. V](https://arxiv.org/abs/2405.15061) find the metal direction in a perturbative material treatment. This agrees in sign with the sampled lossless control. The Drude susceptibility here need not be small and the polar example changes dielectric absorption as well as resumming the internal field. [The Sec. VI estimate](https://arxiv.org/abs/2501.17793) near 0.1 nm/s for a 100 nm sphere is about a factor twelve below the magnitude of the polar example. Matching a radius alone fixes neither the angular efficiency nor the heat per mass, and the difference remains quantitatively unresolved. [Reid et al., Sec. V](https://arxiv.org/abs/1708.01985) find the gold direction for silica–gold spheres of radii 1 and 10 micrometres in cold surroundings. Those sizes, bath and optical functions differ. The single polar oscillator here is not a fit to silica. These comparisons do not isolate which approximation accounts for each difference.

## Drag

To first order in $v/c$, aberrated thermal illumination in the rest frame has directional change bounded by $(|v|/c)\,T_b\partial_{T_b}B_\omega(T_b)$, $T_b=300$ K. This follows by Doppler shifting the Planck occupation. Momentum transfer along any axis is at most twice the extinguished energy divided by $c$, including elastic scattering. Therefore
$$
 |\Delta F_z|\le\Gamma |v|,\qquad
 \Gamma=\frac{8\pi}{c^2}\int T_b\partial_{T_b}B_\omega\,\langle A_{\rm ext}\rangle\,d\omega .
$$
With the same numerical quadrature $M/\Gamma$ is about $2.3\,10^{11}$ s at resolution 7. Even this conservative drag scale exceeds the cooling time by eleven orders of magnitude. During cooling the fractional velocity correction relative to the largest speed is bounded by $\Gamma t/M$ to first order. There is a long nearly constant-speed interval in the specified bath. This estimate excludes gas collisions, mechanical supports, fluctuating orientation and external temperature gradients.

[Milton et al.](https://arxiv.org/abs/2405.15061) motivate the cooling problem. My [earlier response-expansion work](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943) addresses a different approximation. Here the common absorption calculation replaces the weak-material expansion.
