# Static response moments for Janus recoil and an independent check of the published seventh-power kernel

The moment decomposition identifies the magnetic dipole and electric quadrupole interferences of Müller and Krüger (15). The normalized geometry integral of Milton et al. equals −(2π/27)(ka)⁸ R(ka). The proof derives the identity and the script checks it by independent hemisphere and disk integrations.

[Müller and Krüger, Eq. (15)](https://arxiv.org/pdf/1510.08376) give the general small-object power, distinct from their dilute Eq. (16). [Milton et al., Eqs. (5.2b), (5.7a)](https://arxiv.org/pdf/2405.15061) and [the later account, Eq. (5.8)](https://arxiv.org/pdf/2501.17793) give the quadratic kernel and its small-ball limit. The review refers to the corresponding formulas as (35b), (40a) and (21). [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943#issuecomment-8115498816).

Use the $e^{-i\omega t}$ convention. Material 1 is above and 2 below. The radiation occupation difference is $\Delta n=n(\omega,T')-n(\omega,T)$ and $k=\omega/c$. The following calculation gives the first generically nonzero coefficient under a regular static-limit assumption, and the **whole radius dependence** at quadratic order in contrast.

## Eliminating extinction first

Write $\langle\cdot\rangle$ for the uniform incident angular average with both polarizations summed. For a reciprocal isothermal body the spectral emissivity into direction $n$ is the absorptivity from propagation direction $-n$ with time-reversed polarization, in cross-section units by detailed balance. Subtract the equal-temperature state. Multiplication by the outgoing momentum and reversal of direction give the force
\[
 F_z=\int_0^\infty \frac{\hbar k^3}{2\pi^2}\Delta n\langle n_z C_{\rm abs}(n)\rangle d\omega
 =-\int_0^\infty \frac{\hbar k^3}{2\pi^2}\Delta n\langle n_z C_{\rm sca}(n)\rangle d\omega .
\]
The factor uses radiance per polarization $\hbar\omega^3 n/(8\pi^3 c^2)$ times $4\pi/c$. Reciprocity transposes the forward scattering matrix under reversal so the polarization-summed extinction is even. This avoids relying on cancellation among separate emission multipoles.

## Fixed constitutive law

On the unit ball let $\mathcal S=(I-\chi\mathcal G_0)^{-1}\chi$, with $\chi=\epsilon-1$, and $\mathcal G_0$ the distributional Hessian of $1/(4\pi|x|)$ acting by convolution on zero-extended polarization. This includes the contact term. Define real-input response matrices $P e=\int\mathcal S e$ and $M_j e=\int\mathcal S(x_j e)$, complex in general. Assume the electrostatic inverse is bounded at the frequency considered. The scaled outgoing electric volume kernel is $(\nabla\nabla+(ka)^2 I)e^{ika|x|}/(4\pi |x|)$. Its order-$ka$ Hessian vanishes, the difference from the static operator being bounded in norm by $O((ka)^2)$ by the integrable $1/|x|$ majorant. The first correction therefore comes from the incident plane wave.

In the far field project onto the plane normal to outgoing direction $s$ with $\Pi_s=I-ss^t$. After removing $k^2a^3/(4\pi)$ the matrix is
\[
 \Pi_s[P+ika(n_jM_j-s_j\!\int x_j\mathcal S\,1)+O((ka)^2)].
\]
Repeated Cartesian indices are summed. The outgoing linear term integrates to zero by parity in $s$, and $\int\Pi_s d\Omega_s=8\pi I/3$. Hence
\[
 \langle n_z C_{\rm sca}\rangle
 =-\frac{k^5a^7}{3\pi}\sum_j\operatorname{Im}\operatorname{tr}
 [P^\dagger M_j (4\delta_{zj}I-e_z e_j^t-e_j e_z^t)/15]+o(a^7).
\]
The tensor in parentheses is the average of $n_z n_j\Pi_n$. This formula uses static response to a linear incident field as well as the ordinary polarizability. Frequency integration of the expansion requires domination, for example bounded static response and a polynomial majorant on the normalized remainder with integrable Planck weighting. It is not a uniform assertion through singular lossless resonances or arbitrary infrared poles. Vanishing contrast or equal temperatures can give identically zero force.

## Correspondence with the small-object multipoles

[Müller and Krüger, Sec. III.C, Eq. (15)](https://arxiv.org/pdf/1510.08376) already identify the seventh power without weak contrast. The following identifies the two interference channels of that formula in Cartesian language. For a constant test polarization $e$ let $D_{ij}(e)=\int x_j(\mathcal S e)_i$. Transpose reciprocity of the static Green kernel, including its contact term, implies $\mathcal S^t=\mathcal S$ by $(I-\chi\mathcal G_0)^{-1}\chi=\chi(I-\mathcal G_0\chi)^{-1}$. The transpose is bilinear, without complex conjugation. Thus column j of $D(e)$ is $M_j^t e$. The outgoing amplitude to this order is proportional to
$$
 \Pi_s[P e-ika D(e)s] .
$$
Here we isolate the outgoing odd term for a constant incident field. In an outgoing momentum average the incoming linear term is even in s and drops. The trace part of D disappears after projection. Its antisymmetric part acts as a cross product with s, a magnetic dipole pattern. Its symmetric traceless part gives the spherical gradient of $s^t D_{\rm st} s/2$, an electric quadrupole. Their interference with the electric dipole $\Pi_s P e$ is precisely the pair of channel types in (15), of orders $a^4$ times $a^3$. The Cartesian weights follow from $\langle s_z s_j\Pi_s\rangle$ in the preceding display, or by interchanging incoming and outgoing polarizations using reciprocity. For a scalar translate of the origin, $M_j$ changes by a real multiple of $P$, whose contribution to the imaginary trace is zero. The addition is the static moment recipe for these channels using uniform and linear test fields. This comparison does not require a new claim of the power or of a general multipole formula.

## Confirmation of the published dilute coefficient and finite-size kernel

At first order $P=(2\pi/3)(\chi_1+\chi_2)I$, $M_z=(\pi/4)(\chi_1-\chi_2)I$ and $M_x=M_y=0$. Thus the leading quadratic result is
\[
 F_z^{(2)}\sim\frac{\hbar a^7}{27\pi}\int_0^\infty k^8\Delta n\,\operatorname{Im}(\chi_1\chi_2^*)\,d\omega .
\]
For a lossless upper dielectric and lossy metal below this points down for a hotter ball. This reproduces the small-size coefficient of [Milton et al.](https://arxiv.org/abs/2405.15061). The nonzero $a^7$ interference excludes [the ninth-power onset in Eq. (16)](https://arxiv.org/abs/1510.08376) for the same generic materials, regardless of hemisphere labeling. Both results concern the quadratic term. It is enough to use a real positive constant upper contrast and a lower weak damped Lorentz oscillator, for which the seventh-order integral has strict sign.

At arbitrary radius multiply the last integrand by
\[
 R(x)=\frac{27}{8\pi^2 x}\int_0^2 \frac{u^2}4
 [1+(1-u^2/2)^2]
 \frac{4\pi j_1(xu)}{xu}
 \frac{2\pi[2-2\cos(xu)-xu\sin(xu)]}{(xu)^3}\,du,\quad x=ka .
\]
Indeed the Born volume transform is the mean contrast times the ball transform plus half the difference times the transform of $\operatorname{sign}z$. Condition on $n-s=u v$ for two uniform independent directions. The density of $u$ is $u/2$, the conditional mean of $n$ is $uv/2$, and the polarization trace is $1+(1-u^2/2)^2$. Only the interference survives. The angular average of $v_z$ times the imaginary signed transform is $2\pi\int_0^1 t^2 j_1(xut)dt$, yielding the last factor. Its small-argument limit divided by $xu$ is $\pi/6$, giving $R(0)=1$ independently.

## The published quadratic integral in the same normalization

Write $F(q)$ for the unit ball transform and $iG(q)$ for the transform of the signed ball with sign positive above, using $e^{iq\cdot x}$. Both $F,G$ are real. To compare the dimensionless integral in [Milton et al., Sec. V](https://arxiv.org/pdf/2405.15061), let $I$ denote their physical geometry integral and $\mathcal I=8\pi a I$ its dimensionless version. Their upper-hemisphere surface minus disk formula is the divergence theorem applied to the volume integral of half the z derivative of $\operatorname{tr}[(\operatorname{Im}\Gamma)^2]$. For separation vector y,
$$
 \operatorname{Im}\Gamma(y)=\frac{k^3}{4\pi}\left\langle\Pi_n e^{ikn\cdot y}\right\rangle_n
$$
by applying $k^2 I+\nabla\nabla$ to the scalar sine kernel. Take the opposite sign of the phase for the second factor, which leaves its average unchanged. For $q=x(n-s)$ the product of the upper transform and conjugate lower transform is $(F+iG)^2/4$. Its imaginary part is $FG/2$. Differentiation and the real part give
$$
 I=-\frac{k^7a^6}{64\pi^2}
 \left\langle (n_z-s_z)[1+(n\cdot s)^2] FG \right\rangle_{n,s}.
$$
The average is twice the integral multiplying $27/(8\pi^2x)$ in $R(x)$ above, by the density $u/2$. Hence
$$
 \mathcal I(x)=-\frac{2\pi}{27} x^8 R(x).
$$
This identifies the entire finite-radius quadratic kernel as the known one. The independent four-variable quadrature in the verification script compares the original surface and disk integral at four radii against the one-dimensional expression.

## Dispersive check

Use [Reid et al. Eq. (15)](https://arxiv.org/abs/1708.01985) for Au and the three-factor [infrared silica fit, Table 3](https://doi.org/10.3390/nano11010120) extrapolated across the quadrature range, at 300 K against zero. [Two quadrature settings](trace/check.txt) give a small-radius slope 6.99992 between 10 and 20 nm. At 1 and 10 micrometres the finite-size quadratic coefficients are $-3.314\,10^{-16}$ and $-2.369\,10^{-11}$ N. The decade ratio is 71485, effective exponent 4.854, far from both 7 and 3. These are coefficients for scaling both susceptibilities by a common parameter evaluated formally at unit scale. Gold is far outside weak contrast. The calculation therefore answers the comparison for the same quadratic method and does not constitute a full-contrast reproduction of Reid's force or a refutation of their numerical data.
