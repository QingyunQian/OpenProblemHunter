# PC-001943 | A seven-order lossless rear texture for 6 µm silicon

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Design result.** An ideal spatially dispersive surface achieves 0.85340 unpolarized silicon absorptance against 0.73377 for the specified fixed-pitch reference over 930–1000 nm. Each 10 nm bin, for either polarization, clears 95% of its reference. The construction specifies a single passive reciprocal delayed surface kernel on identical hexagonal-lattice cells and uses Maxwell mode matching. Its main qualification is that the surface is a nonlocal multiport termination. A local etched dielectric profile or experimental nanofabrication process realizing that kernel is not established.

## One fixed structure

Use air, a lossless $n_c=1.70$ front coating of thickness $\lambda_0/(4n_c)$, a 6 µm crystalline silicon layer and the structured lossless rear mirror below. Set $\lambda_0=0.965$ µm and triangular Bravais pitch $p=0.350$ µm. The smallest nonzero reciprocal magnitude is $2\pi g$ with $g=2/(\sqrt3p)$. Throughout the band $1<n_c<g\lambda<n_{\rm Si}<\sqrt3 g\lambda$. Thus air has only the specular order, while the first six diffracted orders propagate inside silicon and reflect internally at the front. Their small axial velocity makes the optical path long.

The following prescription defines the actual boundary operator separately in each primitive parallelogram cell. Use normalized spatial Fourier functions and two orthogonal seven-dimensional subspaces. In the first take constant $x$ polarization and TE harmonics on the first reciprocal star, and in the second constant $y$ and TM harmonics. For each opposite pair choose the same real tangential unit vector, perpendicular or parallel to the reciprocal vector, respectively. Choose $G_1,G_2,G_3$ in directions $0,60,120$ degrees. Order the basis
\[
 0,G_1,G_2,G_3,-G_3,-G_2,-G_1 .
\]
Changing origin just translates the texture. There is no conversion between the two subspaces at normal incidence.

At the rear let $H'$ denote the signed tangential magnetic coordinate in vacuum admittance units such that downgoing waves obey $H'=ZE$, upgoing $H'=-ZE$. Define port variables $a=E+H'/Y$, $b=E-H'/Y$ with constant real $Y=3.59$. Impose $b=S a$. For a real lossless silicon index at the design wavelength, the admittance diagonal is $Z_0=(n,y,y,y,y,y,y)$ with $y=\sqrt{n^2-(g\lambda_0)^2}$ for TE and $n^2/\sqrt{n^2-(g\lambda_0)^2}$ for TM. If $P$ sends index $j$ to $j+1\bmod7$, put
\[
 T=Z_0^{-1/2}P Z_0^{1/2},\quad M=I+Z_0/Y,\quad N=I-Z_0/Y,\quad
 S_0=(N+MT)(M+NT)^{-1}.
\]
This is the conversion from the desired power-normalized cyclic reflection to fixed port variables. The cyclic shift obeys reciprocity because reversing order signs sends the transpose back to the same shift. In the real basis of constant, cosine and sine profiles, $S_0$ is symmetric unitary, also checked explicitly by the script. Its real and imaginary parts commute and have common real orthonormal eigenprofiles $v_j$. Write their eigenvalues of $S_0$ as $e^{i\theta_j}$, $0\le\theta_j<2\pi$. The complete rear texture in the time domain is
\[
 b(x,t)=\sum_j v_j(x)\!\int_{\rm cell}v_j(x')^T a(x',t-\ell_j/c)\,d^2x'
       +(\Pi_\perp a)(x,t-\lambda_0/c),
\quad\ell_j=\lambda_0[1+\theta_j/(2\pi)] .
\]
Here $j$ runs over the fourteen profiles and $\Pi_\perp$ projects onto their orthogonal complement. All lengths are fixed. Each real orthogonal component is reflected after a positive delay. Thus energy returned by any time cannot exceed energy supplied, integrated energy is conserved, and reciprocity holds. Even the shortest delay exceeds the cell diameter divided by $c$. This is an ideal lossless mode transformer and delay-line model. The additional lossless storage is part of the specified reflector.

At design frequency a normal wave is successively sent into all six trapped orders before returning to specular. Ignoring front recirculation, the geometrical silicon path in the lossless design limit is $2d+12d/\sqrt{1-(g\lambda_0/n)^2}$. Away from that wavelength the mirror no longer cycles perfectly. The calculation below uses its fixed delays over the entire band.

## Verification and linewidths

Use $e^{-i\omega t}$. Linearly interpolate 300 K silicon $n$ and intensity attenuation $\alpha$ on the 10 nm table in the script and use $\tilde n=n+i\alpha\lambda/(4\pi)$. At each wavelength recompute $Z$, $M,N$ with this complex index. The physical tangential-field reflection and round trip from the front are
\[
 B=(M-SN)^{-1}(SM-N),\quad W=E B E,\quad
 E_{jj}=\exp(2\pi i d\sqrt{\tilde n^2-\lambda^2 g_j^2}/\lambda),
\]
where $g_0=0$ and all others equal $g$. With diagonal internal Fresnel reflection $J$ of the coating and air, the upgoing wave is $(I-WJ)^{-1}W e_0 t_{\rm in}$. The seven-dimensional reduction is exact for this kernel at normal incidence. Higher harmonics are uncoupled by construction. Integrate the Poynting flux at the top inside silicon, check zero flux into the mirror and compare with $1-|r_{\rm air}|^2$. The two external polarizations have identical weights. Use a specified 5778 K blackbody incident photon spectrum proportional to $\lambda^{-4}/[\exp(14387.77/(5778\lambda))-1]$ with wavelengths in µm. This ideal solar weighting omits atmospheric bands.

| Band (nm) | $x$ | $y$ | Mean | Fixed-pitch reference |
|---|---:|---:|---:|---:|
| 930–940 | .92234 | .93370 | .92802 | .90218 |
| 940–950 | .91166 | .91850 | .91508 | .85962 |
| 950–960 | .89489 | .89374 | .89432 | .80628 |
| 960–970 | .86913 | .86599 | .86756 | .74503 |
| 970–980 | .83025 | .83404 | .83214 | .67709 |
| 980–990 | .80533 | .79902 | .80217 | .60226 |
| 990–1000 | .71741 | .72903 | .72322 | .52162 |
| Full band | .85174 | .85506 | .85340 | .73377 |

The last column uses $1-\exp[-2\sqrt3\pi n^2(p/\lambda)^2\alpha d]$. The ratio of integrated means is 1.16303. The reference uses a smoothed density of modes. Here the near-cutoff first star is sampled over a restricted band, and the reflector has its own reactive storage. Exceeding the stated reference is not a violation of a general sum rule. Increasing midpoint resolution from 1,400 to 11,200 changed the overall mean by less than $2\times10^{-6}$.

To measure radiative widths remove silicon extinction, analytically continue the real index linearly within each bin and solve $\det(I-WJ)=0$ for complex wavelength with $0<\operatorname{Im}\lambda<2$ nm. A numerical contour winding count agrees with the distinct Newton roots in each bin, seven or eight per polarization, 53 per polarization overall. Define width as $-2\operatorname{Im}(1/\lambda_{\rm pole})$ and local spacing by half the difference of adjacent real inverse wavelengths, omitting the two endpoints. The following controls change only the front escape coupling by replacing the quarter-wave coating index, keeping the rear kernel fixed.

| Coating index | Median width/spacing $x$ | Median $y$ | Mean absorption | Ratio to reference |
|---:|---:|---:|---:|---:|
| 1.00 | .183 | .182 | .61259 | .83485 |
| 1.40 | .393 | .389 | .79625 | 1.08515 |
| 1.70 | .710 | .703 | .85340 | 1.16303 |

For the selected design the 10th–90th percentiles are .615–.764 and .646–.745. Thus broadening the radiative lines to a substantial fraction of their spacing improves the integrated response. This is a comparison of radiative poles, without imposing a common Lorentzian or asserting infinite overcoupling of every resonance. The pole diagnostic uses local dispersion fits. The real-frequency absorption calculation is independent of pole extraction.
