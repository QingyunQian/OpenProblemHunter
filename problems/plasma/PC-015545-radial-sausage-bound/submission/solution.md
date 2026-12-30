# PC-15545 · A radial-profile bound on the trapped fast interpretation of V772 Ori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Slow-mode sloshing versus sausage-mode interpretation of hydrodynamically modeled flare pulsations](https://openrsi.foundation/openrsi-physics/commons/p/PC-015545/)

**Partial result**

For a straight, transversely pressure-balanced tube with arbitrary radial structuring I prove $P\le 2\pi a/(j_{0,1}c_{s,\min})$ on the supersonic trapped sausage branch with a sub-external-Alfvén evanescent exterior. At the V772 Ori model size and a 10 MK interior floor this gives at most 4.56 ks versus the observed roughly 10.8 ks.

This excludes a class of fast interpretations at the sloshing-fit dimensions. It leaves other geometries, slow sausage modes, cool sheaths, leakage and the direct multi-channel comparison open. The stellar dimensions are conditional fit inputs.

## Radial variational bound

Work in ideal adiabatic MHD, without gravity, flow or twist. Allow piecewise smooth axial field $B(r)$, density $\rho(r)>0$ and pressure $p(r)>0$ in $0<r<a$, with $p+B^2/(8\pi)=P_0$ constant. Let $c_s^2=\gamma p/\rho$, $v_A^2=B^2/(4\pi\rho)$, $\gamma=5/3$. Consider a regular axisymmetric compressive mode $\exp(ikz-i\omega t)$ with radial displacement $\xi$ and $\omega^2>k^2\max_{\rm int} c_s^2$. The result does not require a uniform interior Alfvén speed or a density contrast prescribed in advance.

Write $D\xi=(r\xi)'/r$. The Eulerian pressure shifts from advection cancel in total pressure $\Pi$ by force balance. The Lagrangian gas pressure perturbation is $-\gamma p(D\xi+ik\xi_z)$ and the magnetic pressure contribution after subtracting advection is $-B^2 D\xi/(4\pi)$. The axial equation is $(\omega^2-k^2 c_s^2)\xi_z=-ikc_s^2 D\xi$. Eliminating $\xi_z$ yields

$$\Pi=-H D\xi,\quad H=\frac{B^2}{4\pi}+\frac{\gamma p\,\omega^2}{\omega^2-k^2c_s^2},\qquad \Pi'=\rho(\omega^2-k^2v_A^2)\xi.$$

At interfaces $\xi$ and $\Pi$ are continuous. In a uniform evanescent exterior with $\Pi\propto K_0(\kappa r)$, $\kappa>0$, and $\omega^2<k^2v_{Ae}^2$, we have $\Pi(a)/\xi(a)=\rho_e(k^2v_{Ae}^2-\omega^2)K_0(\kappa a)/[\kappa K_1(\kappa a)]>0$. More generally the proof only uses nonnegative real boundary work. Integrating the radial equation by parts gives

$$\omega^2\int_0^a\rho|\xi|^2r\,dr=
\int_0^a(H|D\xi|^2+k^2\rho v_A^2|\xi|^2)r\,dr
+a\bar\xi(a)\Pi(a).$$

Since $H\ge\gamma P_0$ and $\rho\le\gamma P_0/c_{s,\min}^2$, the remaining scalar quotient is bounded below by $c_{s,\min}^2 j_{0,1}^2/a^2$. Indeed minimizing $\int|D\xi|^2r\,dr$ at fixed $\int|\xi|^2r\,dr$ gives $-(D\xi)'=\lambda\xi$ with natural boundary $D\xi(a)=0$. The regular first solution is $J_1(\sqrt\lambda r)$ with $J_0(\sqrt\lambda a)=0$, and the singular zero solution is inadmissible. This proves the period bound, including at finite gas pressure.

## Conditional observation test

Use the full tube length $L=20R_\odot$ and generous radius $a=0.06L$ from the light-curve modelling of V772 Ori in Reale et al. (§3, particularly the count-rate normalization). The quoted radius is an average. Take it as the straight-cylinder radius for this test. With $R_\odot=6.957\,10^{10}$ cm and mean particle mass $0.6m_p$, the period ceilings for 10, 50 and 142 MK **floors** are 4555, 2037 and 1209 s. The latter two are sensitivity tests, since measured high temperatures need not be lower bounds everywhere. The measured modulation is about three hours (§4). At this period the fundamental axial phase speed $2L/P$ is 2577 km/s, above even the 142 MK sound speed for this composition.

A three-hour trapped mode in the stated class needs at least $a/L=0.142$ at a 10 MK floor or $0.318$ at 50 MK. Keeping $a/L=0.06$ would require at least 47 or 106 solar radii respectively. Keeping both fitted dimensions requires some interior material at or below 1.78 MK. The bound thus quantifies how much the independent transverse structure would have to change before such a fit is worth attempting.

## Verification and limits

The verifier checks the radial quotient on the saturating Bessel function and trial functions in structured equilibria. It also finds a finite-beta trapped mode by matching internal $J_0$ and external $K_0$ pressure and radial displacement, using

$$m^2=\frac{(\omega^2-k^2c_s^2)(\omega^2-k^2v_A^2)}
{(c_s^2+v_A^2)\omega^2-k^2 c_s^2v_A^2}.$$

It takes $a=c_{si}=\rho_i=1$, $v_{Ai}=1.2$, $ka=0.06\pi$ and equal field and gas pressure across a density drop of 3600. The first root has $\omega=3.77453$ and $P/P_{\rm bound}=0.6371$. This is a consistency test, not a measured contrast. A preliminary smaller contrast allowed the root bracket to extend into a propagating band and was discarded.

Leaky or driven responses need not satisfy the boundary sign, and slow or mixed continua need not satisfy the sound-speed condition. The bound uses the period of the linear mode. Producing a much longer emission envelope by beating or a separate driving period requires a different test. Multidimensional time evolution with forward-folded counts for the two stars and solar loops is still needed for uniqueness.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015545/)

[Reale et al., stellar light curves and geometric inputs](https://arxiv.org/pdf/1802.05093) · [Finite-beta sausage context](https://academic.oup.com/mnras/article/534/3/1928/7760388)
