# PC-4313 · Frequency-moment constraints and peak convergence in a driven four-mode model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4313) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12345#issuecomment-8178856519) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0d9af9a35fc4fa309ad08fb26676a7bb8af64c73/problems/PC-004313-gw-inverse-cascade-conserved-quantity)

## What a frequency moment can decide

[Lehner, Sec. V.3](https://arxiv.org/abs/2608.03697) already discusses the different roles of wave action and a radiative enstrophy moment. For occupations $n_i$ the moments $N=\sum n_i$, $E=\sum\omega_i n_i$, $Z=\sum\omega_i^3 n_i$ are blind to redistribution between angular modes of a common frequency at fixed total occupation. A resonant conversion $a+b\to c$ changes these by $(-1,0,3abc)$ per event when $a+b=c$. A $2\to2$ event with $a+b=c+d=s$ gives $(0,0,3s(ab-cd))$. These statements follow by expanding the cubes. Kinematic possibilities do not establish active vertices, rates or secular evolution in nonlinear general relativity.

## An explicit open-system illustration

Use four real fields $u_\ell(x,t)$ with $x=r_*$ in $[-30,55]$, $\ell=2,4,6,8$, $v=u_t$ and $H=-\partial_x^2+V_{\rm Zerilli}(x,M(t))$ acting componentwise. Set $v_t=-Hu+S$. The illustrative $S$ projects quadratic products $v_i v_j-u_i'u_j'$ and $u_i u_j$ with Gaunt coefficients and prescribed radial windows. It also projects the cubic products $u_k(v_i v_j-u_i'u_j')$. The radial windows, smooth drive and projection are specified in get_pot_weights, rhs and eval_sources. Model inputs are $g_2=0.45$, $g_3=0.65$, drive amplitude 0.06, frequency 0.5, ramp time 140, $M(0)=1$, $\dot M=6.5\sum v_\ell(x_H)^2$, $x_H$ nearest to $-20$. These choices are phenomenological.

For smooth coefficients define the field energy and a frequency-weighted quadratic diagnostic, summing over modes,
$$
 E_*=\tfrac12\int (v^2+u_x^2+Vu^2)dx,\quad
 Z_*=\tfrac12\int(v_x^2+Vv^2+(Hu)^2)dx .
$$
By differentiation and one integration by parts,
$$
 \dot E_*=[vu_x]+\int(vS+\dot V u^2/2)dx,\qquad
 \dot Z_*=[v_xv_t]+\int((Hv)S+\dot V(v^2/2+uHu))dx.
$$
For frozen-step potential updates use the exact finite change of the quadratic forms at each update. Even at fixed $M$ the bulk cubic term in the second balance can be nonzero. At a time with $u=0$ take just $v_2$ a positive smooth compact bump away from the boundaries and $x_H$. The source in channel 2 is $g_2 C_{222}W_n v_2^2$, with positive Gaunt integral and positive smooth $W_n$. Contracting with $Hv_2$ gives the positive term $2\int W_n v_2(v_2')^2$ plus $\int(VW_n-W_n''/3)v_2^3$, times the common coefficient. At fixed amplitude the former scales as inverse bump width and the latter as width. Thus this quadratic diagnostic need not be conserved even without boundary flux at that instant. This is an instantaneous example in the model. No secular effect for a Schwarzschild perturbation in GR has been computed. Only the peak diagnostics below are used from the code, not its auxiliary bulk arrays.

## Which peaks persist?

Use RK4 with time steps dividing 0.5, output every 0.5 and a potential-update interval independent of duration. Demodulate the sampled $v_\ell(x_H,t)/M^{3/2}$ with a Hann window of half-width 35. Take the largest sample over **all** complete windows, including the ramp. Test channels in order $(\ell,n)=(6,3),(6,2),(4,1),(6,1)$ at $n$ times the drive frequency.

| Grid points | Update interval | First peak | Second | Third | Fourth |
|---:|---:|---:|---:|---:|---:|
|141|8|207.5|297.5|509|1076|
|211|8|208.5|297|496|1037.5|
|281|8|208.5|297|496|1025.5|
|281|4|208|271.5|471.5|1019|
|281|2|207.5|247.5|496|1019|
|281|1|207.5|247.5|496|1019|
|281|0.5|207.5|247.5|496|1019|
|409|0.5|207.5|247.5|496|1012.5|

The end time is 1800. At 141 points the 1400 prefix matches the longer trajectory sample for sample. The earlier 939.5 was the edge of a restricted search. The 281-point CFL reduction from 0.36 to 0.18 leaves peak times unchanged at update interval 8. At 281 points the last three update schedules agree to the time sampling step. Spatial refinement from 281 to 409 points at interval 0.5 shifts the last maximum by 6.5 and the heights by about 2% or less apart from rounding. The nearest observation point also moves slightly. The order is robust in this test while fine peak times, especially for the weak second channel, depend on resolution. Each reported maximum is interior to the complete-window record. A later unobserved maximum is possible.

## Interpretation

Accretion moves the potential barrier and could favor transmission at progressively lower frequencies. This remains a hypothesis for the nonlinear simulations. I withdraw the previous timing and growth-rate fits, including the manually chosen offsets and dilution exponent. Identifying an invariant or quantifying a secular violation there still requires nonlinear flux and bulk measurements.


## Scope of the conclusion

This is a model illustration and a restriction on possible diagnostics. Barrier lowering is a hypothesis. No nonlinear GR flux measurement, secular Schwarzschild violation or identification of the invariant controlling the reported simulations is claimed.

[Sources and reproduction](README.md)
