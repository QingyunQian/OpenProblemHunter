# PC-11846 | Wave-only forcing does not determine the limit

**Answer to the necessity question.** Both zero and strictly positive limiting transfer are possible under the stated restrictions on the forcing. We construct statistically homogeneous stationary ensembles of exact unsteady rotating Navier–Stokes solutions. In the positive example the two definitions in the question agree, the force is bounded uniformly in rotation rate, and its support can lie in an arbitrarily thin fixed radial shell. There is no energy at wave numbers tending to zero.

**Scope.** The examples are organized random wave fields. The angular distribution of the bounded force can concentrate as rotation increases. There is no requirement in the question of a prescribed angular law, independence of the forced Fourier coefficients, a broadband cascade or selection by attraction from generic initial data. The construction addresses what follows from the specified hypotheses. It does not predict the outcome of a turbulence experiment with a fixed generic forcing law. In particular it gives a mechanism different from a cumulative flux in a random-phase closure. For context see [*Dimensional transition in rotating turbulence*](https://arxiv.org/pdf/1401.5620) and [Gomé and Frishman, §V.C](https://arxiv.org/pdf/2509.18323).

## Geometry and prescribed input

Use the Leray projector $P$ and write the equation as

$$
 \partial_t U+P(U\cdot\nabla U)+2\Omega P(e_z\times U)+\mathcal D U=F,\qquad
 \mathcal D=-\nu\Delta+\mu P_{\rm low}.
$$

$`P_{\rm low}`$ is a fixed Fourier cutoff $`|k|\le k_d`$ and $`\mu>0`$. Fix $`k_f,\epsilon>0`$ and any small $`\nu>0`$ giving the desired high forcing Reynolds number. Choose $`a>0`$ small compared to $`k_f`$, put $`b=(k_f^2-a^2)^{1/2}`$ and take $`2a<k_d<k_f`$. Both $`k_f`$ and $`(k_f^2+8a^2)^{1/2}`$ lie strictly in the specified shell about $`k_f`$ by taking $a$ sufficiently small. All these scales are then held fixed.

Take a horizontal unit vector $e$ and a unit vector $s\perp e$ with $`s_z>0`$. Let $n=e\times s$. For the moment let $ae,bs$ be box wave vectors and set $`K=(a^2+b^2)^{1/2}`$. We allow rounding of $a,b,s$ below. Put

$$
 X=ae\cdot x+\theta,\qquad Z=bs\cdot x+\eta,\qquad
 A(t)=A_0[1+\tfrac12\cos(\omega t+\zeta)]
$$

with independent uniform phases and fixed $`\omega>0`$. This supplies spatial homogeneity and stationarity. Define

$$
 \Psi=\frac{A(t)}{K}\cos X\cos Z,\quad
 u=-(\partial_s\Psi)e+(\partial_e\Psi)s,\quad
 w=A(t)\cos X\sin Z,\quad
 W=B(t)\sin(2X),
$$

where $`\partial_s=s\cdot\nabla`$, $`\partial_e=e\cdot\nabla`$. Set

$$
 G(t)=\frac{ab}{2K}A(t)^2,\qquad
 \lambda=\mu+4\nu a^2,\qquad
 B(t)=\int_{-\infty}^t e^{-\lambda(t-r)}G(r)\,dr.
$$

The velocity is $`U=u+(w+W)n`$. All its coefficients are explicit functions of time and the sampled parameters. Prescribe the external force by the following formula, with $`U_f=u+wn`$,

$$
 F=(\partial_t+\nu K^2)U_f+2\Omega P(e_z\times U_f)
       +(u\cdot\nabla W)n . \tag{1}
$$

This is a prescribed trigonometric body force. It can be generated before solving the equation, with no velocity measurements or feedback.

## Direct verification

All fields are independent of the coordinate along $n$ and $u$ is divergence free. For each time the planar stream function is a Laplace eigenfunction, hence the planar self-advection has zero curl and zero mean and is a gradient. The other terms follow from

$$
 u\cdot\nabla w
 =-\frac{ab}{K} A(t)^2\sin X\cos X(\sin^2 Z+\cos^2 Z)
 =-G(t)\sin(2X).
$$

Both transverse advections are solenoidal. For any nonzero wave vector $k$, the projected Coriolis operator on $k^\perp$ is rotation by a right angle times $`k_z/|k|`$ before the factor $2\Omega$. In particular it vanishes on the slow harmonics $\pm 2ae$. The equation for those harmonics is precisely $\dot B+\lambda B=G$. The remaining equation is (1).

Only $\pm ae\pm bs$ and $\pm3ae\pm bs$ can occur in (1), since the last term multiplies an $X$ harmonic by $`\cos(2X)`$. Every forcing mode has nonzero vertical wave number and lies in the prescribed shell. At such a mode the two inertial-wave polarizations span the solenoidal plane. The only slow velocity is $Wn$ at the fixed large-scale wave number $2a$. Neither its energy nor the forcing scale follows the box size.

Write the overbar for a time or phase average, with spatial averages taken per unit volume. Slow nonlinear input equals

$$
 T_s=\tfrac12\overline{BG}=\tfrac{\lambda}{2}\overline{B^2}>0, \tag{2}
$$

since the stored energy is $B^2/4$. The spatial mean square of $u$ is $A^2/4$, and that of $w$ is $A^2/4$. Total energy balance therefore gives

$$
 \overline{\langle U\cdot F\rangle_x}
 =\tfrac12\nu K^2\overline{A^2}+\tfrac12\lambda\overline{B^2}.
$$

This is a positive quadratic plus a positive quartic in $`A_0`$. It determines a unique positive $`A_0`$ giving exactly $\epsilon$, continuously in the wave numbers and independently of their orientation and of $\Omega$. Equations (1)–(2) show explicitly where the energy of the unforced plane comes from.

## Continuum and fast-rotation limits

Fix a frequency $`\Omega_*>0`$. At each fixed $`\Omega\ge 2\Omega_*`$ choose $`s_z=\Omega_*/\Omega`$, with $e$ along the first box axis and $s$ in the other two coordinates. Round $a$ and the horizontal and vertical components of $bs$ to their nearest box wave numbers, renormalizing $b,s$ accordingly. Eventually the vertical component is nonzero for **every fixed** rotation rate. The strict shell and drag separations persist. The formulas above, with injection normalized in each box, converge along any $`L_h,L_z\to\infty`$. Also $`2\Omega|k_z|/|k|`$ on the primary modes tends to $`2b\Omega_*/k_f`$. The limiting force is uniformly bounded. One can round the vertical component down on sufficiently large boxes for the same uniform bound there.

For each fixed $\Omega$ all wave harmonics lie outside the wedge once $\delta$ is less than half of $`bs_z/\sqrt{9a^2+b^2}`$ and the box is large enough. The wedge then contains exactly the slow part of the velocity, so its net nonlinear input is (2) as well. This proves for either definition, in the requested order,

$$
 \lim_{\Omega\to\infty}\lim_{\delta\downarrow0}\lim_{L_h,L_z\to\infty}
 \frac{T_{\rm wedge}}{\epsilon}=\frac{\lambda\overline{B^2}}{2\epsilon}\in(0,1).
$$

In particular the construction does not place the forced waves inside a shrinking wedge in the first limit. In this bounded-force version the slow polarization tends to the vertical. The question counts the kinetic energy of the entire $`k_z=0`$ plane. If the force norm is unrestricted one may instead keep $s$ fixed with $`s_z`$ bounded below. The identical transfer then has a fixed horizontal fraction $`s_z^2`$, and the Coriolis term in (1) grows with rotation while doing zero work.

The continuum ensemble need not have isolated spectral atoms at the primary wave vectors. For example mix over a small rectangle of $a,b$ strictly satisfying the same shell inequalities and over $`s_z`$ in $`[\Omega_*/(2\Omega),\Omega_*/\Omega]`$ with smooth densities. The maps $`(a,b,s_z)\mapsto(\pm a,\pm b\sqrt{1-s_z^2},\pm b s_z)`$ have full rank in the interior, as do the versions with $3a$. The wave spectrum is then absolutely continuous at each fixed rotation. The cutoff argument is uniform on these parameter boxes. Compactness and (2) give a strictly positive averaged answer independent of rotation.

Finally, a single oscillating transverse plane wave with wave vector $ae+bs$ and uniform spatial and temporal phases, forced by its linear residual, has identically zero advection. Its amplitude can likewise be set by viscous dissipation to give input $\epsilon$. It gives zero in both definitions. Thus radial localization and fixed mean power alone do not select a universal transfer. A claim specific to a forcing ensemble needs additional assumptions on that ensemble.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
