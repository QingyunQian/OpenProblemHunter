# A screened-core bound for the hydrogen 1S–2S and ground-state hyperfine clock ratio

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Specification and result

Consider a universally mass-coupled scalar with $n=1$, $V=\Lambda^5/\phi$, $\Lambda=10^{-7}$ eV, $\beta=10^6$ and reduced Planck mass $M=2.435\,10^{27}$ eV. Compare two media with ambient minima $F=10^{-8},2\,10^{-8}$ eV. All field calculations use natural units. In each medium use local atomic units defined with the common ambient mass factor already removed. Common time dilation cancels in the ratio. The absolute difference of fractional shifts, to first order in the residual mass coupling and including the mixed hyperfine term, is bounded by
$$
 \left|\Delta\log(\nu_{\rm hf}/\nu_{1S-2S})\right| <1.07\,10^{-27}.
$$
This is below even a prospective $10^{-18}$ fractional comparison. The parameters specify a field-theory example, not a viable dark energy fit.

Use the static classical field of a uniform proton mass ball of radius $R=1$ fm in a background of density $M\Lambda^5/(\beta F^2)$. Treat the electron as a probe. For the spectrum use the Coulomb monopole and the leading Pauli hyperfine interaction smeared over the nuclear ball, with fixed dimensionless magnetic factors, fixed radius in ambient units, and a spin centroid for the optical line. This retains finite mass and magnetization profiles while neglecting electromagnetic charge-radius corrections, nonlinear electronic backreaction, radiative and relativistic corrections. The number bounds the chameleon contribution in this approximation.

## Enclosing the nonlinear profile

Define $S=3\beta m_p/(4\pi M R^3)$ and $F_c=(F^{-2}+S/\Lambda^5)^{-1/2}$. The radial solution satisfies
$$
 (r^2\phi')'=r^2[\Lambda^5(F^{-2}-\phi^{-2})+S\,1_{r<R}],
 \qquad\phi'(0)=0,\quad \phi(\infty)=F.
$$
The constants $F_c,F$ are ordered sub- and supersolutions. Solve first on finite balls with outer datum $F$ by minimizing the strictly convex gradient plus effective potential functional, clipping to this interval. Pass to an exhaustion using the uniform bounds and radial equation. In the interior $r^2\phi'$ increases from zero and outside it decreases but cannot turn negative with the upper limit $F$. The deficit $u=F-\phi$ satisfies $\Delta u\ge m_\infty^2 u$ outside, $m_\infty^2=2\Lambda^5/F^3$. Comparison on each finite ball gives the following envelope also in the limit, ensuring the correct boundary value. The monotone right side gives uniqueness.
$$
 0\le u(r)/F\le
 \begin{cases}1-F_c/F & r\le R,\\
 (R/r)\exp[-m_\infty(r-R)]&r\ge R .
 \end{cases}
$$
If $\phi(R/2)>2F_c$, then $\Delta\phi\ge 3S/4$ throughout the outer half of the ball. Integrating twice from $R/2$ forces a rise of at least $(3S/4)R^2/12>F$, impossible. Hence throughout the inner half $\phi\le 2F_c<7.53\,10^{-24}$ eV. The maximum exterior deficit at the surface is less than 0.00331 times the bare Coulomb field $\beta m_p/(4\pi M R)$ in either medium. This is a screened source. At one Bohr radius the relative deficit is below $1.89\,10^{-5}$. The bound below uses the entire envelope and allows an arbitrarily steep surface layer.

## Spectral and mixed terms

Let $x=r/a_0$, $a_0=1/(\alpha m_r)$ for reduced mass $m_r$, $b=R/a_0$, $a=m_e/(m_r\alpha^2)$ and $\eta=\beta F/M$. Put $s=-\beta u/M$, $s_N$ its mass average over the nucleus and $t=(m_r/m_e)s+(m_r/m_p)s_N$. Then $|s|\le\eta\min(1,b/x)$, $|t|\le\eta$ and $t$ is increasing with total variation at most $\eta$. The leading residual Hamiltonian in Hartrees is
$$
 H_0=-\Delta/2-1/x,\qquad B=a s+\tfrac12\nabla\cdot(t\nabla).
$$
This is the divergence-form kinetic energy for inverse masses expanded to first order, including the reduced mass correction. The proton rest shift is state independent. With $\langle1/x\rangle_j=1/j^2$ and $\langle-\Delta\rangle_j=1/j^2$, $|\mu_j|=|\langle B\rangle_j|\le\eta(ab+1/2)/j^2$. Consequently the optical fractional bound is $(10/3)(ab+1/2)\eta$ by the $3/8$ gap. Radial symmetry prevents $2P$ mixing.

The hyperfine splitting probes the perturbed electron density. Let $\psi=e^{-x}/\sqrt\pi$ and write the orbital correction as $\psi y$ with $\langle y\rangle_{1S}=0$. Then
$$
 D(x)=B\psi/\psi=as+(t-2t/x-t')/2,\qquad
 y'(x)=\frac{2e^{2x}}{x^2}\int_0^x z^2e^{-2z}(D(z)-\mu_1)\,dz .
$$
This radial reduced-resolvent identity follows by applying $H_0+1/2$ to $\psi y$. It accounts for the entire virtual spectrum. Define $W=3\,1_{x<b}/(4\pi b^3)$ and $F_b(x)=\min((x/b)^3,1)$. In particular $F_b'=4\pi x^2 W$ and
$D_b=\int_0^\infty e^{-2x}F_b'(x)\,dx=\int W e^{-2x}d^3x$.
The hyperfine fractional shift, including the spatial mass gradient, is
$$
 \frac{\int W e^{-2x}(2y-s-s_N)\,d^3x-\int_0^\infty s'(x)e^{-2x}F_b(x)\,dx}{D_b}.
$$
The first term in the average uses the full radial correction. To see the origin and coefficient of the final integral, write the uniformly magnetized ball potential as $\mathbf A=C(\boldsymbol\mu\times\mathbf x)F_b/x^3$, suppressing common dimensional factors. In $\boldsymbol\sigma\cdot\boldsymbol\pi\,(2m_e(x))^{-1}\boldsymbol\sigma\cdot\boldsymbol\pi$ the spin part contains $e\boldsymbol\sigma\cdot\nabla\times[(1-s)\mathbf A]/(2m_e)$. The remaining spin-orbit term from the radial inverse mass acting on the S wave vanishes. For any radial $f$ the angular average of $\nabla\times(f\mathbf A)$ is $2C\boldsymbol\mu(fF_b)'/(3x^2)$, since the angular average of $\hat x(\hat x\cdot\boldsymbol\mu)$ is $\boldsymbol\mu/3$. There is no jump in $F_b$ at the surface. The nuclear moment supplies the independent factor $1-s_N$. Products of two perturbations are dropped.

There is an exact simplification. The electron magnetic part in units of the unperturbed interval equals
$$
 -\frac{\int e^{-2x}(s F_b)' dx}{D_b}
 =-\frac{\int e^{-2x}s F_b\,dx}{\int e^{-2x} F_b\,dx}\in[0,\eta].
$$
Both boundary terms vanish. In particular even a thin surface layer cannot add a separate order-$\eta$ cost to this bound. The derivative term alone lies between $-\eta e^{2b}$ and zero by monotonicity and $D_b\ge e^{-2b}$. With $-s_N\in[0,\eta]$ the entire magnetic term lies in $[0,2\eta]$. Between the two media its difference is thus at most twice the **larger** $\eta$. The conservative sum of the two medium bounds below is also valid.

For $x\le1$, use $|D-\mu_1|\le \eta(1+ab)(1+1/x)+t'/2$ in the integral. Then $|y'|\le 2e^2\eta[5(1+ab)/6+1/2]$. Above one, integrate from infinity using the vanishing weighted integral. The normalized tails of $z^2e^{-2z}$ and $ze^{-2z}$ are bounded by $5/4$ and $3/4$ respectively after division by $x^2e^{-2x}$. The derivative term again costs at most $\eta/2$ before the factor two. Hence $|y'|\le20\eta(1+ab)$ everywhere. Centering and $\langle x\rangle_{1S}=3/2$ give
$$
 |\delta\log\nu_{\rm hf}|\le[40(1+ab)(3/2+b)+2]\eta .
$$
The two media give hyperfine ceilings $3.421\,10^{-28}$ and $6.842\,10^{-28}$. Adding both optical and hyperfine bounds gives the stated result without assuming cancellation. The upper bound uses the nonrelativistic expansion specified above and does not estimate absolute Standard Model clock systematics.
