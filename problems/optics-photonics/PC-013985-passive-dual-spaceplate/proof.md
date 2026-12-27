# PC-13985 · A passive two-layer spaceplate with a uniform visible-band phase certificate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Claim and physical scope

Yes at the level of passive, causal, spatially dispersive Maxwell media. Fix **one** desired air length $L$ between 1 and 4 mm, set $d=100\,\mu{\rm m}$ and $R=L/d$. The same two planar layers throughout the 400–700 nm band and the entire cone $\sin\theta\le0.2$ give, for both polarizations,

$$|t|^2>0.99999,\qquad
\left|\arg_{\rm cont}t(\theta)-\arg_{\rm cont}t(0)
 -k L(\cos\theta-1)\right|<0.004\ {\rm rad}.\tag{1}$$

Here $t$ is the transmission amplitude between the outer faces in air, $k=\omega/c$. The angular phase error is less than 0.00064 of a wave. We give the material equations and bound the continuous domain analytically.

This is an existence result under **passivity alone with no material inventory specified**. It uses very strong electric and magnetic oscillator strengths and in-plane dynamics. No claim of manufacturability, realistic electronic oscillator density or availability in a library of local dielectric films is made. The layers have no modulation, gain, prescribed input-dependent drives, or hidden extra propagation distance along the normal.

## A local system of material equations inside each layer

Use energy-normalized vacuum units so Maxwell's equations are
$\partial_t D=c\nabla\times H,\ \partial_t B=-c\nabla\times E$,
and in air $D=E,\ B=H$. Let $\omega_-,\omega_+$ be the angular frequencies at 700 and 400 nm. Use two layers of equal thickness $d/2$ with

$$g_1=0.8(R-1),\qquad g_2=1.2(R-1),\qquad
\Omega=1000\,\omega_+,\quad m=10^{-5}\omega_-,\quad
\gamma=10^{-10}\omega_-.$$

In a layer with parameter $g$ take two independent identical material systems, one coupled to $F=E$ and the other to $F=H$. Each has a two-component tangent displacement $u$ and scalar $v$. Let $\nabla_t$ denote the **in-plane spatial** gradient and $J$ the $90^\circ$ in-plane rotation. Define a positive stiffness operator $\mathcal K$ by the quadratic density

$$\mathcal V=\tfrac12\left(
|\Omega u+cJ\nabla_t v|^2+c^2|\nabla_t\cdot u|^2+
m^2(|u|^2+v^2)\right),\quad
\int\mathcal V=\tfrac12\langle (u,v),\mathcal K(u,v)\rangle.$$

Take zero past data and solve

$$(\partial_t^2+\gamma\partial_t+\mathcal K)(u,v)
  =\sqrt g\,\Omega(F_{\rm tan},0).$$

The electric system adds $\sqrt g\,\Omega u_E$ to the tangential $D$, the magnetic system adds $\sqrt g\,\Omega u_H$ to the tangential $B$. Normal relative coefficients are both one. These equations have no normal spatial derivative in the material variables. Only the ordinary Maxwell tangential continuities are needed at the interfaces.

**Passivity and causality.** Multiplying each material equation by its velocity and integrating gives the rate of change of the sum of kinetic and potential energies plus nonnegative dissipation $\gamma\int(|\dot u|^2+\dot v^2)$. This equals the work from $F$ on the respective extra induction. It cancels exactly against the work term in Maxwell's energy equation. The total stored energy, including $(|E|^2+|H|^2)/2$, is positive. This proves passivity also for fields outside the design band and at arbitrary transverse wave number.

In a local energy balance the material flux parallel to any unit tangent has absolute value bounded by
$c|\Omega u+cJ\nabla_t v|\,|\dot v|+c^2|\nabla_t\cdot u|\,|\dot u|$,
at most $c$ times the material energy. Together with the Maxwell flux bound this gives a front speed at most $c$ by integration outside the expanding light cone. For each transverse wave vector the response is retarded, and the high-frequency limit at fixed wave vector is vacuum. The construction therefore also controls propagation of disturbances in the plane. Its spatial dispersion does not require instantaneous signals between different transverse locations.

## Plane-wave response

Use $e^{-i\omega t}$, transverse wave vector $\xi$ and abbreviate

$$Q=c^2|\xi|^2,\qquad w=\omega^2-m^2+i\gamma\omega,\qquad
s=|\xi|/k,\qquad h=\sqrt{1-s^2}.$$

The two tangential eigenvalues of both relative constitutive tensors, along $\xi$ and perpendicular to $\xi$ respectively, are

$$A=1+\frac{g\Omega^2}{\Omega^2+Q-w},\qquad
B_t=1+(A-1)(1-Q/w).\tag{2}$$

Indeed the longitudinal component of $u$ has stiffness $\Omega^2+Q+m^2$. For the transverse component and $v$ the stiffness after subtracting $m^2$ is the Hermitian matrix with diagonal $\Omega^2,Q$ and off-diagonal entries $i\Omega\sqrt Q,-i\Omega\sqrt Q$ up to the orientation convention. Its resolvent's first diagonal entry is $(1-Q/w)/(\Omega^2+Q-w)$. This proves (2) including the continuous limit at normal incidence. The tensors are reciprocal, even in $\xi$ and the electric and magnetic responses are equal.

Take $\xi$ along the first tangent axis, and $z$ along the plate normal. For TE use the column $(E_y,-H_x/h)^\top$, and for TM use $(H_y,E_x/h)^\top$. Eliminating the normal field by Maxwell's equations gives the identical transfer equation

$$\frac{d\Psi}{dz}=ikh
\begin{pmatrix}0&A\$B_t-s^2)/h^2&0\end{pmatrix}\Psi.\tag{3}$$

In air forward and backward waves are proportional to $(1,1)^\top$ and $(1,-1)^\top$. All columns are continuous across the layers.

First compare to the reference $m=\gamma=0$ with the same finite $\Omega$. Write
$A_0=1+g/(1-\omega^2 h^2/\Omega^2)$. Now $B_t-s^2=A_0 h^2$. Equation (3) is exactly matched to air, with a real multiple of the same off-diagonal Pauli matrix in each layer. The total phase is

$$\Phi(h)=kd\,h\left[1+\frac{R-1}{1-\delta h^2}\right],\qquad
\delta=\omega^2/\Omega^2\le10^{-6}.$$

The response at fixed angle need not be achromatic in absolute phase. The relative error is bounded by

$$|\Phi(h)-\Phi(1)-kL(h-1)|
\le kd (R-1)\delta\,\frac{3(1-h)}{(1-\delta)^2}<0.00372.\tag{4}$$

Indeed differentiate $h^3/(1-\delta h^2)$ between $h$ and 1. Use $kd\le500\pi$, $R-1\le39$ and $h\ge\sqrt{0.96}$.

## Positive pinning and nonzero damping

We next check the stated strictly pinned dissipative plate. Since $|w-\omega^2|/\omega^2\le2\cdot10^{-10}$,

$$|A-A_0|\le
\frac{2\cdot10^{-10}\,g\,\delta}{(1-\delta)^2},\qquad
\left|\frac{B_t-s^2}{h^2}-A\right|
=\left|(A-1)\frac{s^2}{h^2}\left(1-\frac{\omega^2}{w}\right)\right|
\le\frac{g}{1-\delta}\frac{0.04}{0.96}
\frac{2\cdot10^{-10}}{1-2\cdot10^{-10}}.$$

Thus the matrix in (3) without $ikh$ differs from its reference by at most $9\cdot10^{-12}g$ in spectral norm. The reference propagator is unitary. In its interaction picture the norm of the integrated perturbation in the sense of the integral of its norm is bounded by

$$\beta=kd(R-1)\,9\cdot10^{-12}<5.6\cdot10^{-7}.$$

The transfer matrix therefore differs from the reference by at most $e^\beta-1<6\cdot10^{-7}$, by the integral equation and Grönwall's inequality. This bound also holds after the unitary change to air forward and backward amplitudes. The determinant is exactly one because the generator is traceless. For illumination from the left with no incoming wave on the right this gives $t=1/M_{22}$ for the total transfer $M$ in that basis. Since $M_{22}$ is within $6\cdot10^{-7}$ of $e^{-i\Phi}$, the power transmission is at least $(1+6\cdot10^{-7})^{-2}$ and the continuous phase differs from $\Phi$ by less than $10^{-6}$ radians. Applying this at the desired angle and on axis and adding (4) proves (1).

The model distinguishes a material constraint from a passivity constraint. Matching both polarizations relies on dual electric and magnetic response. The lower tangential eigenvalue depends on transverse momentum through a passive internal coordinate. A restriction to local nonmagnetic glass or semiconductor stacks would remove these design freedoms and is a different materials question.
