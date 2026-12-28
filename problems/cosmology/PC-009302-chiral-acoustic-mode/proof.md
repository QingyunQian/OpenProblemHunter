# Thermal sidebands slow initial chiral growth but raise the final field in a periodic radiation plasma

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I use comoving variables with $\Theta=aT$, $u=\mu_5/T$, $w=\mu_{\rm el}/T$. All constants below specify a nondimensional plasma. The matched means are $\langle\Theta\rangle=1,\langle u\rangle=0.06$, zero net electric charge and the same magnetic seed. Matching these intensive means does not match the initial integrated energy and chirality at second order. I give the distinction explicitly.

## Transport

At small bulk speed take the nonconvective electric and axial fluxes to be
$$
 j=s\Theta(E+v\times B)+C\Theta u B+c\Theta^2wu\,\omega-d\Theta^2\nabla w,
\quad j_5=C'\Theta w B+c_5\Theta^2\omega-d_5\Theta^2\nabla u,
$$
where $\omega=\nabla\times v$. Constants incorporate susceptibilities in the normalization of the potentials. The number currents add $q_av$ with $q_a=\Theta^3 u_a$ at leading order in speed, $u_a=w,u$. In MHD without displacement current put $j=\nabla\times B-q_{\rm el}v$. For a fractional fluctuation $\theta$ about $\Theta_b$, at fixed $u,w,v,B$ define $J=\nabla\times B$, $Q=\Theta_b^3w$. The explicit first variation of the induction RHS is $-\nabla\times\delta E$ with
$$
 s\,\delta E=-\theta(J+2Qv)/\Theta_b-\theta\Theta_b(cwu\omega-d\nabla w).
$$
The temperature in the chiral magnetic term cancels the conductivity in this form. For chemical evolution use
$$
 (\partial_\tau+v\cdot\nabla)u_a=-u_a(\nabla\cdot v+3D_\tau\log\Theta)
       +\Theta^{-3}(S_a-\nabla\cdot j_a),\qquad
 (S_{\rm el},S_5)=(0,C E\cdot B).
$$
Thus the explicit perturbation adds $-3u_a D_\tau\theta$ and
$\Theta_b^{-3}[\delta S_a-\nabla\cdot\delta j_a-3\theta(S_a-\nabla\cdot j_a)_b]$.
Here $\delta j=-3\theta Qv$, $\delta j_5=\theta C'\Theta_b wB+2\theta\Theta_b^2(c_5\omega-d_5\nabla u)$ and $\delta S_5=C\delta E\cdot B$. The curls and divergences act on the products, including $\theta$. Perturbations of the other dynamical fields follow by varying the displayed unexpanded equations.

## A closed initial spectrum

Use longitudinal flow along $z$ and transverse magnetic field represented by $b=B_x+iB_y$. Write $Z=kz$, $t=k\tau$, $k=0.04$, period $2\pi$ in $Z$. Initially
$$
 b=0.005e^{-iZ},\quad \Theta=1+\epsilon\cos4Z,\quad v=w=0,\quad u=0.06.
$$
Vorticity vanishes, the electric current is transverse, and $w=0$ is preserved. Take $C=s=1$ and $kd_5=0.04$. For the fluid use $p=\Theta^4/3$, rest energy $\Theta^4$, lab energy $e$, momentum $S=(e+p)v$ and $q=\Theta^3u/\sqrt{1-v^2}$. We keep the radiation perfect-fluid boost and specify first-gradient lab-frame diffusion and viscosity. With $J'=i\partial_Z b$ the dimensionless system integrated is
$$
 E=kJ'/\Theta-u b-ivb,\quad b_t=-i\partial_Z E,\quad
 e_t=-\partial_Z S+\mathrm{Re}(J'^*E),
$$
$$
 S_t=-\partial_Z(Sv+p-0.065\,\partial_Zv)+\mathrm{Im}(J'^* b),
 \quad q_t=-\partial_Z(qv-0.04\Theta^2\partial_Zu)+\mathrm{Re}(E^*b)/k .
$$
Thus work, including Joule heating, drives the temperature. The closure neglects electric field energy at MHD order and chemical corrections to the imposed radiation equation of state. The radiation inversion uses $\Theta^4=e-Sv$. The integrated Lorentz force is zero by periodicity.

## Independent endpoint predictions

Projection on the seed gives initial log growth per unit $t$
$$
 \gamma(0)=u_0-k\langle1/\Theta\rangle=u_0-k/\sqrt{1-\epsilon^2}.
$$
This is the initial projected rate. Sidebands appear at first order, the coherent shift at second order. It is not a constant rate through nonlinear evolution.

Integration by parts conserves $\mathcal E=\langle e+|b|^2/2\rangle$ and $\mathcal Q=\langle q\rangle-\sum_{j\ne0}|b_j|^2/(2kj)$ for Fourier modes $e^{ijZ}$. The initial thermal terms are $1+3\epsilon^2+3\epsilon^4/8$ and $u_0(1+3\epsilon^2/2)$. Scalar modes are multiples of four and $j=-1\bmod4$ for $b$. On the stationary single-mode branch $E=0$, $u_f\Theta_f=k$ and $y=|b_f|^2$ solves
$$
 y=2k(\mathcal Q-k\sqrt{\mathcal E-y/2}).
$$
This also gives a zero change in saturation at matched *integrated* invariants if the same branch is reached.

| $\epsilon$ | Initial rate | Predicted final rms | Evolved at 520 |
|---:|---:|---:|---:|
|0|0.0200000|0.04032718|0.04032718|
|0.02|0.0199920|0.04033908|0.04033908|
|0.05|0.0199499|0.04040173|0.04040173|

The program integrates the conservative equations by Fourier projection and RK4. Refining 36 to 60 nodes and halving the step changes the last amplitude by less than $10^{-10}$. Both integrated drifts stay below $2\,10^{-11}$ in the recorded tests. Peak speeds are below 0.03 in the sampled evolution. The change of sign between early and late effects depends on the matched observables. The calculation does not assume that a general three-dimensional turbulent state converges to one mode.
