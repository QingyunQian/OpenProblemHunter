# PC-2276 · A moment-conserving kinetic benchmark separating true entropy growth from velocity smoothing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Distinguishing irreversible entropy production from phase-space mixing in solar-wind turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-002276/)

**Partial result**

An angular harmonic of order at least three gives a positive, streaming distribution with exactly constant local density, flow and temperature, even under a moment-conserving collision operator. I derive its collisional entropy, the finite entropy increment on the ν^(−1/3) time scale, and a velocity resolution threshold. A fixed resolution can show the same limiting entropy for collisionless and collisional solutions.

The benchmark isolates parallel phase mixing. It uses a conserving Fokker–Planck model and a uniform guide field. The full Alfvénic cascade, Coulomb kernel, kinetic simulations and spacecraft validation remain open.

## A positive solution with no fluid-moment source

Use periodic $z$ along a constant magnetic field, one velocity component $v$ parallel and $w\in\mathbb R^2$ perpendicular. Normalize thermal speed and mean number density to one. Let $M$ be the unit Gaussian in three velocities. Use streaming $v\partial_z$, gyromotion $\Omega\partial_\theta$ and the collision operator
$$
C[f]=\nu\nabla_{\mathbf v}\cdot[(\mathbf v-\mathbf u_f)f+T_f\nabla_{\mathbf v}f],
$$
where $\mathbf u_f,T_f$ are the local mean and one third of the central second moment. Integration by parts verifies conservation of number, momentum and kinetic energy. A neutralizing Maxwellian species can be left unperturbed. Choose integer $m\ge3$ and
$$
g(w)=C_m(w_1+iw_2)^m e^{-\alpha |w|^2},\quad \alpha>0,\quad\sup|g|=1 .
$$
Let $P_s g(w)=E g(e^{-s}w+\sqrt{1-e^{-2s}}Z)$ for a standard planar Gaussian $Z$. For $k\ne0$ periodic and $0<a<1$ set
$$
b(t)=k(1-e^{-\nu t})/\nu,\qquad D(t)=\nu\int_0^t b(s)^2 ds,
$$
$$
f=M\left[1+a e^{-D(t)}\operatorname{Re}
\left\{(P_{\nu t}g)(w)e^{i(kz-b(t)v-m\Omega t)}\right\}\right].
$$
This is positive by contraction. The transverse semigroup preserves angular order, so all local moments of degree at most two equal those of $M$. Thus the nonlinear collision operator reduces exactly to its constant-coefficient form. On dividing the equation by $M$ its velocity generator becomes $\nu(\Delta-\mathbf v\cdot\nabla)$. Comparing parallel phases gives $b'=k-\nu b$, and the loss is $D'=\nu b^2$. Gyromotion cancels the last temporal phase. No linearization in $a$ was used. There is no fluctuating charge or current to source electromagnetic fields in this sector.

## Benchmark and transport through scales

Use entropy per particle over a full spatial period. Its deficit from Maxwellian entropy is
$$
H(t)=E_{w\sim M_\perp}\,\Phi(a e^{-D}|P_{\nu t}g(w)|),\qquad
\Phi(u)=1-\sqrt{1-u^2}+\log[(1+\sqrt{1-u^2})/2].
$$
Indeed $\Phi$ is the uniform phase average of $(1+u\cos y)\log(1+u\cos y)$, as follows by factoring $1+u\cos y$ into conjugate linear factors in $e^{iy}$ and averaging the log series. The reference and Gaussian terms cancel by the moment identities. Integration by parts gives exactly
$$
-H'(t)=-\left\langle\int C[f]\log(f/f_*)\,d^3v\right\rangle_z
=\nu\left\langle\int f|\nabla_{\mathbf v}\log(f/M)|^2\,d^3v\right\rangle_z .
$$
For a finite moving parcel add the outward flux of $-f\log(f/f_*)$ times the relative normal particle velocity to its entropy derivative. Opposite periodic faces cancel here.

At fixed observation time $D\to0$ as $\nu\to0$. But at $t=\tau(\nu k^2)^{-1/3}$, $D\to\tau^3/3$, $\nu t\to0$. Dominated convergence gives integrated production
$$
E\{\Phi(a|g|)-\Phi(a e^{-\tau^3/3}|g|)\}.
$$
The wave stays at the **same spatial mode** while its parallel velocity wavenumber grows as $kt$. The perpendicular relaxation disappears in this limit. A measured positive entropy increment therefore does not require a simultaneous spatial cascade in this sector.

## A resolution experiment with a known answer

Smooth in space with a periodized Gaussian of standard deviation $d$ and in parallel velocity with a Gaussian of standard deviation $s$. Compare with the **equally smoothed** Maxwellian. Conditioning a unit Gaussian on its noisy measurement replaces the parallel phase slope by $b/(1+s^2)$ and multiplies the amplitude by
$$
\exp\left[-k^2d^2/2-b^2s^2/(2(1+s^2))\right].
$$
Thus replace the amplitude in $H$ by this product. At any fixed $s>0$ the filtered deficit tends to zero at the scaled times above even if the true collision term is removed and the same clocks are used. Conversely $s=o((\nu/|k|)^{1/3})$ and $|k|d=o(1)$ recover the unfiltered limit. For $s=\zeta(\nu/|k|)^{1/3}$ there is the finite extra attenuation $e^{-\zeta^2\tau^2/2}$.

For a direct diagnostic use the amplitude of the spatial Fourier component at fixed transverse velocity divided by the smoothed Maxwellian envelope, evaluated at observed parallel velocity zero. At two known $s$ values its log is affine in $s^2/(1+s^2)$ with slope $-b^2/2$. The intercept removes parallel smearing. Correct also for the known spatial factor before integrating $\Phi$. The method requires modes above the instrument floor. Adding smoothing to already unresolved data cannot recover a vanished signal. Fluid moments remain identical throughout, giving a negative control. The predictions are exact tests for this sector, not a decomposition of arbitrary solar-wind observations.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002276/)

- [Kinetic entropy question](https://arxiv.org/abs/2110.07025)
- [Solar-wind context](https://doi.org/10.1038/s41467-026-72082-8)
