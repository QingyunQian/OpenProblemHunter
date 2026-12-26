# Normal modes with a diffusing auxiliary field

Take the photon and heat equations of [Alaeian et al.](https://arxiv.org/abs/1710.01706) in a single standing wave, with a harmonic transverse potential, flat thermal boundaries and infinite transverse plane. There is no independent photon gain, loss or relaxation term here. Below I give a spectral rule for arbitrary repulsive parameters, an exact sign theorem and an example with the profiles resolved. This goes beyond a closed system for a few collective moments (compare [1906.06214](https://arxiv.org/abs/1906.06214)).

## Scaling and background

Write $\omega_c=cq\pi/(nL)$, $m_*=\hbar\omega_c(n/c)^2$, $a=\sqrt{\hbar/(m_*\Omega)}$. Use units $a,\Omega^{-1}$, $0<z<\ell=L/a$ and measure $r\,dr\,d\varphi/(2\pi)$ for the transverse wave $u$ of norm one. Set
\[
 W=(1-\cos(2q\pi z/\ell))/\ell,\quad A=-\Delta_3,\quad D=\kappa/(C_v\Omega a^2),
 \quad \Theta=-\omega_c (dn/dT)\Delta T/(n\Omega),
\]
\[
 G=\frac{-\omega_c(dn/dT)}n\frac{\alpha_{\rm in} c\hbar\omega_c N}{C_v n\,2\pi a^3\Omega^2 D}.
\]
The physical photon density is $N W |u|^2/(2\pi a^3)$. With $B g=Wg$, Dirichlet heat data and the carrier removed,
\[
 i\dot u=(H_o+B^*\Theta)u,\qquad H_o=(-\Delta_2+r^2)/2,\qquad
 \dot\Theta=-D A\Theta+DG B|u|^2.
\]
Thus $K_s=GB^*(A+s/D)^{-1}B$. For $G>0$ minimize
$\langle f,H_o f\rangle+\langle f^2,K_0 f^2\rangle/2$ on unit nonnegative orbitals. Bounded oscillator form norm gives compactness in $L^2$ and hence by interpolation in $L^4$ in two dimensions. The kinetic energy is convex in the density by Cauchy-Schwarz on $|\nabla\rho|^2/\rho$, and $K_0$ is strictly positive as a quadratic form. Uniqueness gives radial symmetry. The minimizer solves $(H_o+K_0 f^2)f=\mu f$, with the second term interpreted as a potential. The resolvent maps $L^2$ into transverse $H^2$, so the potential is bounded. Ground-state positivity gives $f>0$ and $h=H_o+K_0 f^2-\mu\ge0$ with just this kernel. The stationary pair is $e^{-i\mu t} f,GA^{-1}Bf^2$.

## Spectral rule

In the rotating phase frame use perturbations $p+iv,T$, complexifying the real quadratures separately and taking real parts after multiplication by $e^{st+im\varphi}$. Then
\[
 sp=hv,\qquad sv=-hp-fB^*T,\qquad (A+s/D)T=2GB(fp).
\]
For $s\ne0$, $p$ is orthogonal to the ground state. On this complement in each angular sector, put $p=h^{1/2}z$. The rule is
\[
 [s^2+h^2+2h^{1/2} f K_s f h^{1/2}]z=0.
\]
Recover $T$ from the third equation and $v$ from the second, keeping any parallel component. For frequency convention $e^{-i\omega t_{\rm phys}}$ the answer is $\omega=i\Omega s$. Sectors $\pm m$ are degenerate. At zero, fixed norm requires $p\perp f$, and positivity in the second equation paired with $p$ forces $p=T=0$ leaving the phase mode.

For explicit evaluation use the radial Hankel transform of order $|m|$ with measures $r\,dr,k\,dk$. The multiplier is
\[
 G\sum_{j\ {\rm odd}>0}\frac{b_j^2}{k^2+(j\pi/\ell)^2+s/D},\qquad
 b_j=\sqrt{2/\ell}\frac{2(2q)^2}{j\pi((2q)^2-j^2)}.
\]
These are the normalized sine coefficients of $W$. Off the real heat cut $(-\infty,-D\pi^2/\ell^2]$, take zeros of the regularized determinant $\det_2$ of the bracket sandwiched by $h^{-1}$ on both sides. It is identity plus a Hilbert-Schmidt analytic family since $h$ has eigenvalues $2j+O(1)$ in a fixed sector, $h^{-1/2}$ is Schatten 4 and $f,K_s$ are bounded. The operator is invertible at positive real $s$. Finite sections in the exact $h$ basis converge in Hilbert-Schmidt norm locally uniformly for the perturbation and hence locate isolated zeros with multiplicity by the argument principle. On the cut use the three original equations with each heat sine-Hankel coefficient $2G b_j\widehat{fp}$ divided by the corresponding denominator required to give a square-summable $L^2$ field. There is no arbitrary square-integrable homogeneous solution on a resonant circle. The diffusive continuum itself is not a list of discrete transverse photon modes.

## Direction of the instability

Pair with $z$ and take imaginary parts. For every nonreal root,
\[
 \operatorname{Re}s=\frac{G}{D}
 \frac{\|(A+s/D)^{-1}B(fp)\|^2}{\|z\|^2}>0.
\]
Indeed the two imaginary parts have the common factor $2\operatorname{Im}s$, with opposite signs from the resolvent and $s^2$. A nonreal mode cannot have $p=0$ and $W f$ is nonzero almost everywhere. Positive real roots are excluded by positivity. Instantaneous response instead gives the positive squared frequencies of the bracket at $s=0$, and an exact dipole frequency one by translating the orbital with a uniform phase gradient along a classical trap orbit. In the slow-response limit at fixed $G$, isolated nonzero oscillator branches approach the frozen-background gaps of $h$ because $\|K_s\|\le GD\|B\|^2/|\operatorname{Im}s|$. Thus even the dipole can move off the trap frequency. The sign theorem needs no truncation or weak-coupling assumption.

## Numerical example

Use $q=9,L=2$ micrometres, $n=1.33,\kappa=0.168,C_v=1.9\,10^6,dn/dT=-4.8\,10^{-4},\alpha_{\rm in}=0.63$ in SI, and choose $N=10^5$, $\Omega/(2\pi)=40$ GHz. The three resolutions give $\mu\simeq1.05300007$. Here are the lowest radial branches tracked from the frozen problem. The first two frequencies are magnitudes in trap units, followed by amplitude growth per second.

|m|branch|instantaneous|retarded|growth|
|--|--|--|--|--|
|0|0|1.999413|1.973731|5418.0|
|0|1|3.986046|3.967038|2018.9|
|0|2|5.979208|5.963692|1118.2|
|1|0|1|0.974249|10942.9|
|1|1|2.986433|2.967207|2705.8|
|1|2|4.979495|4.963784|1346.7|
|2|0|1.974116|1.961004|2765.4|
|2|1|3.973507|3.960705|1361.8|
|2|2|5.971471|5.959746|846.1|

[Profiles](trace/check.txt) give the real part of $p$ in normalized radial Laguerre functions, first six coefficients with the largest coefficient set to one. The full complex coefficient vector is `u` inside [the solver](verify.py). The density fluctuation is $2fp$. The last two truncations change the sampled growth rates by less than 0.003 per second. The check includes the nonlinear residual of the frequency pencil, normalization, phase and basis tests. These are convergence diagnostics, not certified enclosures. Heat has a long response time here and the small growth rates cannot by themselves predict stability in a pumped, lossy experiment.
