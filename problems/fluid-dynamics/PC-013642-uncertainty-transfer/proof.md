# A stress criterion for Gaussian filtering of turbulent forecasts

## 1. A shape condition on the nonlinear stress

Let $b$ be the reference trajectory, $m=\mathbb E u$ the forecast mean, $R=\mathbb E[(u-m)\otimes(u-m)]$ the uncertainty stress and $\mathcal P$ the solenoidal projection on the periodic box. Assume smooth fields on the forecast interval, or work with the corresponding Fourier Galerkin equations. For any candidate variance parameter $D(t)\ge0$ put
$$
 H=e^{D(t)\Delta},\qquad h=Hb,\qquad
 L_H=H(b\otimes b)-h\otimes h.
$$
A Gaussian with per-coordinate variance $2D$ has this multiplier. Form the independent stress and forcing diagnostic
$$
 r=-\mathcal P\nabla\cdot(R-L_H)
       +\mathcal P(\mathbb E f[u]-H f[b])-\dot D\,\Delta h. \tag{1}
$$
The answer for the **field**, including phases, is that the projected excess stress force and forcing difference must be diffusive on the filtered field, with one coefficient $\dot D$ across modes. Molecular viscosity itself cancels from this test. Subtracting $L_H$ is essential, since filtering an exactly known trajectory already changes its advective flux.

Indeed subtract the filtered reference equation from the averaged equation. With $e=m-h$,
$$
 \partial_t e+\mathcal P(m\cdot\nabla e+e\cdot\nabla h)
      =\nu\Delta e+r .
$$
Thus for a matching initial mean, (1) vanishes throughout the interval **iff** the mean follows this filter. More quantitatively, with $J(t)=\int_0^t\|\nabla h\|_\infty ds$,
$$
 \|e(t)\|_2\le e^{J(t)}
 \left(\|e(0)\|_2+\int_0^t e^{-J(s)}\|r(s)\|_2\,ds\right).
$$
Take the energy inner product, drop the nonpositive viscosity term and use incompressibility. The estimate is sufficient and can be conservative. A close field need not have a small instantaneous derivative residual. Unlike an enstrophy match, (1) tests the whole transfer tensor after projection, including any component orthogonal to $\Delta h$. One can estimate $\dot D$ by projecting the first two terms onto $\Delta h$ at large resolved scales and test other scales without fitting them.

For motivation, a local expansion of the excess stress in the slow field, with translational and rotational invariance, reflection symmetry, no response to uniform velocity, and leading linear response to its gradient, permits just $-2\dot D\,\mathrm{sym}\nabla h$ up to an isotropic pressure and higher gradients. The isotropic fourth-rank response is a linear combination of the three delta pairings, the trace term vanishes and stress symmetry equates the remaining coefficients. Its projected negative divergence is $\dot D\Delta h$. Thus scale-independent transport of coherent momentum by the uncertain motions selects a quadratic Fourier generator and the exponential of that generator gives the Gaussian. Scale dependence, memory or important higher gradients can violate it. Symmetry alone does not ensure these approximations.

## 2. A mechanism for this stress and a falsifier

Consider a patch swept by the uncertain part of a larger-scale velocity. Let $X$ be the displacement **relative to the reference forecast** and $V=\dot X$. In the locally uniform approximation the ensemble is represented by $b(x-X,t)+V$. If $(X,V)$ is jointly centered Gaussian and isotropic, with $\mathbb E X_i X_j=2D\delta_{ij}$, then $\mathbb E V_i X_j=\dot D\delta_{ij}$. Gaussian integration by parts gives
$$
 \mathbb E[V_i b_j(x-X)]=-\dot D\,\partial_i h_j .
$$
The covariance of the translated fields is $L_H$, the covariance of $V$ is spatially constant and the two mixed terms give precisely the excess stress above. This explains the cancellation behind (1). The approximation is exact for Galilean translates with constant random velocity and translation-covariant forcing ignoring the uniform mode. It is a local mechanism for nonuniform uncertainty, not an assertion that white initial perturbations are uniform boosts.

For independent centered isotropic displacement increments $\xi_j$ one also obtains a finite error bound without assuming a Gaussian law. Let $g_j$ be independent Gaussian increments with the same covariances and $\sum_j\mathbb E\xi_j\xi_j^t=2DI$. Then
$$
 \left|\mathbb E e^{-ik\cdot\sum\xi_j}-e^{-D|k|^2}\right|
 \le \frac{|k|^3}{6}\sum_j(\mathbb E|\xi_j|^3+\mathbb E|g_j|^3).
$$
Telescope the characteristic-function product and expand each factor to second order. The first two moments cancel and the other factors have modulus at most one. Many small increments at fixed total variance suppress the error at bounded $|k|\sqrt D$. If instead a single isotropic displacement has fixed length $\sqrt{6D}$, the same covariance gives $\sin(|k|\sqrt{6D})/(|k|\sqrt{6D})$. Matching one moment or one width cannot select the shape. Nor does a sweeping explanation exclude other stress mechanisms yielding (1).

## 3. A spectral test with no displacement assumption

Let $U_q$ be the shell of Fourier coefficients at exact modulus $q$ and $N_q$ the projected nonlinear term **including the force** but excluding molecular viscosity. Define
$$
 J_q=\frac1{q^2}\left[
 \frac{\mathrm{Re}\,\mathbb E\langle U_q,N_q\rangle}{\mathbb E\|U_q\|^2}
 -\frac{\mathrm{Re}\langle\mathbb E U_q,\mathbb E N_q\rangle}
 {\|\mathbb E U_q\|^2}\right].
$$
For positive denominators direct differentiation gives
$$
 -\frac{1}{2q^2}\log\frac{\|\mathbb E U_q(t)\|^2}{\mathbb E\|U_q(t)\|^2}
 =D_q(0)+\int_0^t J_q(s)\,ds, \tag{2}
$$
where $D_q(0)$ is the left-hand expression at zero. For the **reference** ratio replace the first rate in brackets by the corresponding reference shell rate and the denominator inside the log by $\|b_q\|^2$. Equation (2) is exact in both cases. Molecular damping cancels shell by shell. A common accumulated normalized production difference, within $\epsilon$ of $D$, gives a power ratio within factors $e^{\pm 2q^2\epsilon}$ of $e^{-2Dq^2}$. This separates the width from the dependence on wavenumber and tests the latter using triple products. Power equality alone does not certify field alignment.

## 4. A limited numerical test

The verifier evolves a $2\pi$ periodic incompressible Galerkin system with $|k|\le5$ on a $16^3$ grid. Since $3\cdot5<16$, quadratic terms are dealiased on the retained sphere. It uses projected rotational advection, viscosity .045, unit power input at $0<|k|<2$, third-order Runge–Kutta with step .03, a spin-up of 18 and 16 antithetic pairs of small divergence-free broadband perturbations of norm .02. The initial mean equals the unperturbed base. No uniform mode is present.

The time-integrated budget (2) for coherence power, using transfer samples every .06, differs from direct evaluation by at most 0.000190 across the final unforced shells. For a separate shape check estimate $D$ only in $4\le q^2<12$ as minus the log of band coherence power divided by twice the energy-weighted mean $q^2$. This single-band approximation uses the first cumulant of the band. Apply $e^{-2Dq^2}$ mode by mode to predict the higher band $12\le q^2\le25$. The two observed columns divide mean-field high-band power by ensemble mean power and reference power, respectively.

| Time | Predicted | Ensemble denominator | Reference denominator |
|---:|---:|---:|---:|
| 4.5 | .96482 | .96850 | .97001 |
| 6 | .80722 | .81813 | .81431 |
| 7.5 | .31737 | .38934 | .39044 |
| 9 | .02422 | .05916 | .06131 |
| 12 | .00034 | .03383 | .03168 |

The early crossover is compatible with a common quadratic attenuation to useful absolute accuracy. The approximation has visible error by 7.5. Late coherence approaches the scale $1/32$ expected for a finite mean of 32 comparable independent incoherent members, though the pairing prevents assuming independence. Late relative accuracy is poor. These modest-resolution results check the nonlinear diagnostic and illustrate a limitation. They neither duplicate the large ensemble in the cited work nor establish that random sweeping is its unique microscopic cause. To distinguish causes in a larger ensemble, test the stress residual (1), shell transfers (2) and measured relative-displacement characteristic functions separately.
