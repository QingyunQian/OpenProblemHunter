# PC-4609 · A causal inversion for the SQG velocity slope and a cubic bound on direct low-mode contamination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic power-law scaling versus large-scale damping artifact in the third-order longitudinal velocity structure function of SQG turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-004609/)

**Partial result**

I invert the third-order differential relation at finite viscosity with no unknown homogeneous terms. The explicit low-mode contribution after removing the linear Yaglom term is cubic in separation with a viscosity-independent bound under bounded power input. It cannot itself sustain an exponent near 1.1 on a widening inner range with a nondegenerate amplitude. Indirect changes to ageostrophy remain possible.

The asymptotic ageostrophic correlation is still needed. The result controls explicit forcing and damping terms, without assuming the turbulent response to changing drag is small.

## Remove the derivatives from the balance

Use isotropic statistics or angular averages in the setting of Eq. (3.5) of the source. Write $D=\ell\partial_\ell$, $g=S/\ell$, $m=\langle\delta u_\parallel(\delta\theta)^2\rangle/\ell$, $a=\ell\langle a_\parallel(\ell e_1)\omega(0)\rangle$. At positive viscosity assume the regular small-scale behavior $m,g=O(\ell^2)$ with their first three log derivatives and $a=O(\ell^2)$. The cited relation becomes
$$
D(D+2)(D+4)g=-3D(D+2)m-12a .
$$
Indeed each radial derivative on a power multiplies by its current exponent before reducing it by one. The null modes for $g$ are $1,\ell^{-2},\ell^{-4}$, all removed by the small-scale condition.

Set $T_c f=\int_0^1 u^{c-1} f(u\ell)\,du$, the regular inverse of $D+c$. Then
$$
g=-3T_4 m-12T_0T_2T_4 a
=-3\int_0^1 u^3m(u\ell)\,du
-\tfrac32\int_0^1 (1-u^2)^2 a(u\ell)\,\frac{du}{u}.
$$
The last kernel follows by partial fractions. Consequently at nonzero $S$ the local log slope of its magnitude is
$$
1+\frac{-3m+12T_4m-12T_2T_4a}{g}.
$$
All quantities here use smaller separations, including the viscous range. Substituting a pure inertial law down to zero would change the integration constant. In particular ageostrophy deep below the current scale can contribute to the denominator even when it drops out of the numerator up to a power-suppressed tail.

## Which part can directly come from the large scales?

Take spectrally bounded injection and nonnegative linear damping supported at $|k|\le K_0$. In the stationary two-point scalar balance write $F(r)$ for their net source in the radial divergence of the mixed increment flux, apart from viscosity, absorbing any normalization factors into the signed spectral weights. The low-mode term after removal of its constant is a sum or integral of $J_0(kr)-1$ with signed weights of total variation $P$. This follows by angular averaging the two-point balance for homogeneous white-in-time injection and diagonal drag. For drag the unsigned weights are proportional to modal dissipation and bounded by total input, as are those of injection. More generally assume this power bound. By $1-\cos x\le x^2/2$,
$$
|F(r)-F(0)|\le P K_0^2 r^2/4 .
$$
The corresponding part of $m$ is $\ell^{-2}\int_0^\ell r[F(r)-F(0)]dr$, bounded by $C\ell^2$ with $C=P K_0^2/16$. Its contribution to $g$ is bounded by $C\ell^2/2$ and to $Dg$ by $5C\ell^2$ by the two integral formulas. Thus the explicit nonconstant low-mode term in $S$ is at most $P K_0^2\ell^3/32$. This is a bound in physical units, with no assumption of collapse of the ageostrophic term.

For a comparison slope remove that term only, leaving $g_0$. If $|g_0|\ge b\ell^\alpha$ with fixed $b>0$, $\alpha<2$, and $|Dg_0/g_0|\le M$ throughout inner intervals whose upper endpoint tends to zero, the slope change there is at most
$$
\frac{(5+M/2) C\ell^2}{b\ell^\alpha-C\ell^2/2}
$$
once the denominator is positive. This rules out direct curvature from bounded low-mode spectra as an order-one explanation in such an asymptotic range. It says less near the forcing band, at zeros, or if amplitudes collapse. In particular the coefficient of a homogeneous linear piece fixed by smaller scales must not be assigned to the explicit damping curvature. To distinguish indirect changes, the two weighted moments of $a$ in the formulas must be compared across runs with modified drag.

## Prior work on this problem

None

## Sources

[Official statement for PC-4609](https://openrsi.foundation/openrsi-physics/commons/p/PC-004609/)

- [Surface quasi-geostrophic turbulence, Eq. (3.5) and Fig. 9](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/surface-quasigeostrophic-turbulence-the-refined-study-of-an-active-scalar/58E43291F8EC7181A3C6144AD190097D)
