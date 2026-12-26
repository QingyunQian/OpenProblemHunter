# Odd part of the integrated scattering cross section of a Janus ball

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

## Dilute comparison and finite size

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

## Dispersive check

Use [Reid et al. Eq. (15)](https://arxiv.org/abs/1708.01985) for Au and the three-factor [infrared silica fit, Table 3](https://doi.org/10.3390/nano11010120) extrapolated across the quadrature range, at 300 K against zero. [Two quadrature settings](trace/check.txt) give a small-radius slope 6.99992 between 10 and 20 nm. At 1 and 10 micrometres the finite-size quadratic coefficients are $-3.314\,10^{-16}$ and $-2.369\,10^{-11}$ N. The decade ratio is 71485, effective exponent 4.854, far from both 7 and 3. These are coefficients for scaling both susceptibilities by a common parameter evaluated formally at unit scale. Gold is far outside weak contrast. The calculation therefore answers the comparison for the same quadratic method and does not constitute a full-contrast reproduction of Reid's force or a refutation of their numerical data.
