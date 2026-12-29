# PC-9302 · Transient chiral growth at matched conserved totals in a longitudinal model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9302) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/6c1ac842b7dbeb9389df4445540c95bfa531ec26/problems/cosmology/PC-009302-chiral-acoustic-mode) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8175464802)

**Partial result.** In the chosen longitudinal single-seed model the initial thermal fluctuation reduces the projected growth rate at matched energy and chirality. For ε=.05 the seed is 0.035% below that control at t=20. On the same stationary branch the saturation amplitude is unchanged.

Restricted periodic radiation MHD closure. The apparent increase from .040327 to .040402 at fixed intensive means comes from different initial totals. No generic turbulent or transport-only effect is inferred.

I use comoving variables with $\Theta=aT$, $u=\mu_5/T$, $w=\mu_{\rm el}/T$. All constants below specify a nondimensional plasma. The matched means are $\langle\Theta\rangle=1,\langle u\rangle=0.06$, zero net electric charge and the same magnetic seed. Matching these intensive means does not match the initial integrated energy and chirality at second order. I give the distinction explicitly.

## Transport within the specified closure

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

## What the charge truncation removes

The generic transport display above is a restricted closure. In [the source model, Eqs. (39)–(40)](https://arxiv.org/abs/2607.22816) the lab densities include additional projections. In this reduction $\mathbf v\parallel\hat z$, $\mathbf E,\mathbf B,\nabla\times\mathbf B$ are transverse, and $\boldsymbol\omega=\mathbf v\times\partial_\tau\mathbf v=0$. In particular the contractions of $\mathbf v$ with $\mathbf E$, $\mathbf B$ and $\nabla\times\mathbf B$ vanish pointwise, with or without temperature-dependent prefactors. Their time derivatives vanish identically on this ansatz. There is no vector chemical potential or flipping rate here. The independent diffusion prescription and lab charge used above define the test model. The generic formulas cannot be extrapolated to transverse velocities or a three-dimensional plasma.

## Same totals versus same intensive means

For the uniform control with the same totals set $\Theta_c=(1+3\epsilon^2+3\epsilon^4/8)^{1/4}$ and $u_c=u_0(1+3\epsilon^2/2)/\Theta_c^3$. The alternative uniform control has $\Theta=1,u=u_0$. Both use the same seed. The latter control misses initial energy $3\epsilon^2+3\epsilon^4/8$ and chirality $3u_0\epsilon^2/2$. Differentiating the endpoint equation gives
$$
 (1-k^2/(2\sqrt{\mathcal E-y/2}))\,dy=2k\,d\mathcal Q
 -k^2\,d\mathcal E/\sqrt{\mathcal E-y/2}.
$$
The charge and energy shifts compete. The branch is locally unique here. Matching both totals removes this endpoint shift exactly on this branch.

For the resolved seed $A=|b_{-1}|$ evaluate $g=\Re(\dot b_{-1}/b_{-1})$ directly, using the projected right side. At $\epsilon=.05$, 60 modes before filtering and step .025, the fractional amplitude differences below are $A/A_{\rm control}-1$. Last column is $g-g_c$ relative to matched totals.

| t | A | std temperature | vs means | vs totals | rate difference |
|---:|---:|---:|---:|---:|---:|
|0|.005000|.03536|0|0|−1.31e−5|
|1|.005099|.01240|−.000463|−.000426|−6.05e−4|
|5|.005522|.001135|−.000540|−.000356|−1.97e−5|
|20|.007427|2.80e−6|−.001065|−.000351|4.81e−7|
|50|.013127|1.16e−10|−.001885|−.000325|1.39e−6|
|100|.027779|<1e−12|−.001367|−.000192|3.68e−6|
|150|.037728|<1e−12|.000824|−.000047|1.65e−6|
|520|.040402|<1e−12|.001849|−1.49e−11|6.55e−13|

The projected RK4 run is repeated on 36 points with step .05. The output lists both rates and invariant errors for both perturbation sizes. The transient includes advection and sideband coupling as well as transport. No single coefficient is isolated by this comparison. The final amplitude difference at matched means cannot be ascribed to transport.


[Reproduction](checks.md) · [References](sources.md)
