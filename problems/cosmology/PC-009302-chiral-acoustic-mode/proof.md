# PC-9302 · Transient chiral growth at matched conserved totals in a longitudinal model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9302) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/6c1ac842b7dbeb9389df4445540c95bfa531ec26/problems/cosmology/PC-009302-chiral-acoustic-mode) · [Revision-1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8175464802) · [Revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8192451425)

**Partial result.** In the longitudinal single-seed periodic radiation-MHD model ($k=0.04$, $b(0)=0.005\,e^{-iZ}$, $\Theta(0)=1+\epsilon\cos 4Z$, $v(0)=w(0)=0$, $C=s=1$, $\nu=0.065$, $kd_5=0.04$), comparing the perturbed run against the uniform control at matched conserved energy and chirality gives an initial projected growth-rate difference whose leading term is $\Delta\gamma(0) = \epsilon^2(3u_0-5k)/4 + O(\epsilon^4)$, which is negative **only for $u_0/k < 5/3$** (exact crossover $u_0/k \approx 1.676$ at $\epsilon=0.05$). At the baseline $u_0=0.06$ ($u_0/k=1.5<5/3$) and $\epsilon=0.05$, the instantaneous projected rate $g(t)=\Re(\dot b_{-1}/b_{-1})$ lies below the matched-totals control only during the early thermal/acoustic damping transient ($t=0,1,5$) and sits **above** the control at every sampled time from $t=10$ onward as the damped state catches up; the integrated seed amplitude $A(t)=|b_{-1}(t)|$ stays below the control across $t\in[1,300]$ (by $0.035\%$ at $t=20$) before converging to the identical saturation amplitude on the same stationary branch. Changing only $u_0$ above $5k/3$ reverses the sign: at $u_0=0.08$ ($u_0/k=2$) the initial rate exceeds the control ($\Delta\gamma(0)=+2.41\times 10^{-5}$), and at $u_0=0.16$ ($u_0/k=4$) both the initial rate ($\Delta\gamma(0)=+1.73\times 10^{-4}$) and the evolved seed amplitude across $t=5$ to $20$ ($+0.028\%$ at $t=5,10$ and $+0.022\%$ at $t=20$) exceed the matched-totals control before saturating at the same branch amplitude.

Restricted periodic radiation MHD closure. The apparent saturation increase from $0.040327$ to $0.040402$ at fixed intensive means comes from different initial conserved totals. No generic turbulent or transport-only effect is inferred.

I use comoving variables with $\Theta=aT$, $u=\mu_5/T$, $w=\mu_{\rm el}/T$. All constants below specify a nondimensional plasma. The matched baseline means are $\langle\Theta\rangle=1,\langle u\rangle=0.06$, zero net electric charge and the same magnetic seed. Matching these intensive means does not match the initial integrated energy and chirality at second order. I give the distinction explicitly.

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
 b=0.005e^{-iZ},\quad \Theta=1+\epsilon\cos4Z,\quad v=w=0,\quad u=u_0
$$
with baseline $u_0=0.06$ (and sign-condition checks at $u_0=0.08$ and $0.16$). Vorticity vanishes, the electric current is transverse, and $w=0$ is preserved. Take $C=s=1$, $\nu=0.065$, and $kd_5=0.04$. For the fluid use $p=\Theta^4/3$, rest energy $\Theta^4$, lab energy $e$, momentum $S=(e+p)v$ and $q=\Theta^3u/\sqrt{1-v^2}$. We keep the radiation perfect-fluid boost and specify first-gradient lab-frame diffusion and viscosity. With $J'=i\partial_Z b$ the dimensionless system integrated is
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

| $\epsilon$ | Initial rate ($u_0=0.06$) | Predicted final rms | Evolved at 520 |
|---:|---:|---:|---:|
|0|0.0200000|0.04032718|0.04032718|
|0.02|0.0199920|0.04033908|0.04033908|
|0.05|0.0199499|0.04040173|0.04040173|

## What the charge truncation removes

The generic transport display above is a restricted closure. In [the source model, Eqs. (39)–(40)](https://arxiv.org/abs/2607.22816) the lab densities include additional projections. In this reduction $\mathbf v\parallel\hat z$, $\mathbf E,\mathbf B,\nabla\times\mathbf B$ are transverse, and $\boldsymbol\omega=\mathbf v\times\partial_\tau\mathbf v=0$. In particular the contractions of $\mathbf v$ with $\mathbf E$, $\mathbf B$ and $\nabla\times\mathbf B$ vanish pointwise, with or without temperature-dependent prefactors. Their time derivatives vanish identically on this ansatz. There is no vector chemical potential or flipping rate here. The independent diffusion prescription and lab charge used above define the test model. The generic formulas cannot be extrapolated to transverse velocities or a three-dimensional plasma.

## Same totals versus same intensive means, and sign condition for initial growth reduction

For the uniform control with the same totals set $\Theta_c=(1+3\epsilon^2+3\epsilon^4/8)^{1/4}$ and $u_c=u_0(1+3\epsilon^2/2)/\Theta_c^3$. Expanding in $\epsilon$ gives
$$
 \Theta_c^{-1} = 1 - \frac{3}{4}\epsilon^2 + \frac{21}{16}\epsilon^4 + O(\epsilon^6), \qquad
 u_c = u_0\left(1 - \frac{3}{4}\epsilon^2 + \frac{9}{4}\epsilon^4 + O(\epsilon^6)\right),
$$
so the exact initial projected growth-rate difference relative to the matched-totals control is
$$
 \Delta\gamma(0) = \gamma(0)-\gamma_c(0)
 = u_0\!\left(1 - \frac{1+\frac{3}{2}\epsilon^2}{\Theta_c^3}\right)
 - k\!\left(\frac{1}{\sqrt{1-\epsilon^2}} - \frac{1}{\Theta_c}\right)
 = \frac{\epsilon^2}{4}(3u_0 - 5k) + \frac{3\epsilon^4}{16}(5k - 12u_0) + O(\epsilon^6).
$$
Consequently, at leading order $\Delta\gamma(0) < 0$ **holds if and only if $u_0/k < 5/3$** (for $\epsilon=0.05$, the exact zero crossing is $u_0/k = 1.67605$, i.e. $u_0 = 0.06704$ at $k=0.04$). The physical reason is that raising $\Theta$ to $\Theta_c$ to match $\langle\Theta^4\rangle$ lowers $u_c$ relative to $u_0$ by $\frac{3}{4}\epsilon^2 u_0$ (boosting $\gamma(0)-\gamma_c(0)$ by $+\frac{3}{4}\epsilon^2 u_0$), while the nonlinear resistivity average $\langle 1/\Theta\rangle - 1/\Theta_c = \frac{5}{4}\epsilon^2 + O(\epsilon^4)$ lowers $\gamma(0)-\gamma_c(0)$ by $-\frac{5}{4}\epsilon^2 k$.

The alternative uniform control with matched intensive means has $\Theta=1,u=u_0$ and the same seed; it misses initial energy $3\epsilon^2+3\epsilon^4/8$ and chirality $3u_0\epsilon^2/2$. Differentiating the endpoint equation gives
$$
 (1-k^2/(2\sqrt{\mathcal E-y/2}))\,dy=2k\,d\mathcal Q
 -k^2\,d\mathcal E/\sqrt{\mathcal E-y/2}.
$$
The charge and energy shifts compete. The branch is locally unique here. Matching both totals removes this endpoint shift exactly on this branch.

### Baseline trajectory ($u_0=0.06$, $u_0/k=1.5<5/3$, $\epsilon=0.05$)

For the resolved seed $A=|b_{-1}|$ evaluate $g=\Re(\dot b_{-1}/b_{-1})$ directly, using the projected right side. At $u_0=0.06$, $k=0.04$, $\epsilon=0.05$, $b_0=0.005$, $\nu=0.065$, $kd_5=0.04$, 60 modes before filtering and step $0.025$, the fractional amplitude differences below are $A/A_{\rm control}-1$, and the last column is $g-g_c$ relative to matched totals.

| t | A | std temperature | vs means | vs totals | rate difference ($g-g_c$) |
|---:|---:|---:|---:|---:|---:|
|0|.005000|.03536|0|0|−1.31e−5|
|1|.005099|.01240|−.000463|−.000426|−6.05e−4|
|5|.005522|.001135|−.000540|−.000356|−1.97e−5|
|10|.006098|.000607|−.000720|−.000355|+5.93e−7|
|20|.007427|2.80e−6|−.001065|−.000351|+4.81e−7|
|50|.013127|1.16e−10|−.001885|−.000325|+1.39e−6|
|100|.027779|<1e−12|−.001367|−.000192|+3.68e−6|
|150|.037728|<1e−12|.000824|−.000047|+1.65e−6|
|520|.040402|<1e−12|.001849|−1.49e−11|+6.55e−13|

At this baseline ($u_0/k=1.5$), $g-g_c$ is negative only during the early thermal/acoustic damping transient ($t=0,1,5$) and turns **positive** at every sampled time from $t=10$ onward: once $\Theta$ equilibrates, the perturbed run shares $(\mathcal E,\mathcal Q)$ with the matched-totals control while having a slightly smaller magnetic seed $A < A_c$, leaving slightly more remaining axial charge and thus a slightly higher instantaneous growth rate that brings $A(t)$ back onto the identical saturation branch.

### Parameter sweep changing only $u_0$ ($\epsilon=0.05$, $k=0.04$, $n=60$, $\Delta t=0.025$)

Changing only $u_0$ while keeping $k=0.04$, $\epsilon=0.05$, $b_0=0.005$, $\nu=0.065$, $kd_5=0.04$ fixed directly verifies the sign reversal across $u_0/k = 5/3$:

| $u_0$ | $u_0/k$ | $\Delta\gamma(0)$ exact | $\frac{\epsilon^2}{4}(3u_0-5k)$ | $A/A_c-1$ ($t=1$) | $A/A_c-1$ ($t=5$) | $A/A_c-1$ ($t=10$) | $A/A_c-1$ ($t=20$) | $g-g_c$ ($t=10$) | $g-g_c$ ($t=20$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0.06|1.5|−1.31e−5|−1.25e−5|−4.26e−4|−3.56e−4|−3.55e−4|−3.51e−4|+5.93e−7|+4.81e−7|
|0.08|2.0|+2.41e−5|+2.50e−5|−4.41e−4|−2.33e−4|−2.30e−4|−2.25e−4|+8.09e−7|+6.78e−7|
|0.16|4.0|+1.73e−4|+1.75e−4|−5.04e−4|+2.80e−4|+2.80e−4|+2.20e−4|+1.54e−6|−1.27e−5|

Thus growth reduction at matched conserved totals is **not unconditional**: for $u_0/k > 5/3$ the initial projected rate is higher than the control ($u_0=0.08$ and $0.16$), and at sufficiently large $u_0/k$ (e.g. $u_0=0.16$, $u_0/k=4$) the perturbed seed overtakes and exceeds the matched-totals control throughout $t=5$ to $20$ (converging to $|A/A_c-1|=4.18\times 10^{-12}$ at saturation $t=100$).

The baseline projected RK4 run is repeated on 36 points with step $0.05$. The output lists both rates, the $u_0$ sweep, and invariant errors for all tested parameter sets. The transient includes advection and sideband coupling as well as transport. No single coefficient is isolated by this comparison. The final amplitude difference at matched means cannot be ascribed to transport.


[Reproduction](checks.md) · [References](sources.md)
