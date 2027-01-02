# A two-amplitude heat-flux closure with a yielding thin lithosphere

PC-3262 · [Heat-transport scaling laws for intermediate mantle lid regimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

An implicit two-amplitude law predicts both boundary fluxes with no fitted flux coefficients. For the tested roll model the 24-temperature-coefficient closure differs from a 176-coefficient calculation by at most 1.67% in transported heat. At Ra=4500 with unit internal heating, decreasing yield strength from 400 to 140 raises normalized surface flux from 2.357 to 3.064 and basal flux from 1.357 to 2.064.

A reduced thin-sheet, infinite-Prandtl roll model. Thermal resolution and thermal stability are tested within a fixed velocity subspace. Episodic overturn, intrusive heating and spherical geometry are not represented.

Surface and basal heat flux as functions of Rayleigh number, volumetric heating and yield strength in a tractable viscoplastic lid model. I compare steady sluggish and partially yielded rolls over 18 parameter combinations.

## Specified mantle approximation

Use a plane layer of unit depth with a period-two roll, fixed temperatures 1 below and 0 above, unit diffusivity and interior viscosity. Use the imposed temperature difference and conductive flux as scales. Heating $H$ is volumetric. Restrict the infinite-Prandtl Stokes solve to
$$
 (u,w)=\sum_{m=1}^2 g_m(-m\cos(m\pi z)\sin(\pi x),\,\sin(m\pi z)\cos(\pi x)).
$$
These are impermeable and solenoidal. A thin upper sheet resists the surface mode $U=v^tg$, $v=(1,-2)$, with generalized stress $R=\operatorname{clip}(D U,-Y,Y)$. This is a modal viscoplastic law with nonnegative power $RU$. A sinusoidal sheet strain has amplitude proportional to $U$, with the wavelength and projection constants absorbed in $D,Y$. There is no basal drag. Using volume averages, the projected momentum equation is
$$
 K g+v R=Ra\,Ft,\quad K_{mm}=\pi^2(1+m^2)^2/4 .
$$
Here $K$ follows by integrating the squared gradients, $t$ contains temperature perturbation coefficients and $F_{mi}=\langle w_m f_i\rangle$ with $w_m$ the vertical basis function. Set $c=v^tK^{-1}v$, $D=9/c$. Then with $B=Ra K^{-1}Ft$, the exact stress is $\operatorname{clip}(D v^t B/(1+cD),-Y,Y)$ and $g=B-K^{-1}vR$. This solves the implicit rheology even on the yielded branch.

## Flux law

Subtract $T_0=1-z+Hz(1-z)/2$. Use orthonormalized $f_i\propto\cos(n\pi x)\sin(j\pi z)$, $0\le n\le N$, $1\le j\le M$. Define
$$
 L_{ii}=\pi^2(n^2+j^2),\quad
 (A_m)_{ij}=\langle f_i(u_m,w_m)\cdot\nabla f_j\rangle,\quad
 (b_m)_i=-\langle f_i w_m T_0'\rangle .
$$
The steady heat equation gives
$$
 t(g)=(L+\sum g_m A_m)^{-1}\sum g_m b_m,\quad
 Nu_s=1+H/2+g^tFt,\qquad Nu_b=1-H/2+g^tFt .
$$
Insert $t(g)$ in the momentum law and solve just two residual equations, selecting the positive convecting branch. Skew symmetry of $A_m$ ensures the inverse exists. The boundary reconstruction uses conservation: the horizontally averaged upward flux has derivative $H$ and depth average $1+\langle wT\rangle$. Thus heating contributes opposite half-offsets. At finite truncation use these conservative fluxes, not the boundary derivative of a truncated sine series.

## Range check

The proposed closure uses $(N,M)=(3,6)$. Reference calculations use $(6,10)$ and $(10,16)$ with the same momentum ansatz. At all 18 combinations in the script the two finer transported fluxes differ by under 0.06%. The small closure differs from the finest by less than 0.33% through $Ra=4500$ and less than 1.67% at 9000. At $H=1$, $Ra=4500$, the mobility diagnostic $U/\sqrt{g_1^2+4g_2^2}$ takes values 0.176, 0.568, 0.938 at $Y=400,140,40$. At 2300 the two stronger roofs coincide because neither yields. A law in $Ra$ alone would miss that change of strength sensitivity.

The equilibrium is a time-independent solution, so the time average here is exact on that branch. The code also evaluates the spectral abscissa of the linearized thermal ODE with instantaneous momentum feedback. Its Jacobian is $-(L+\sum g_mA_m)$ plus the columns $b_m-A_mt$ multiplied by the derivative of $g$ with respect to $t$, using zero derivative of clipped stress strictly beyond yield. Every finest-grid reported abscissa is negative in the retained symmetry class. These simulations cannot establish attraction from arbitrary mantle states.

## Verification

Run with NumPy and SciPy. Columns are H, Ra, Y, yielded flag, signed mobility, surface and basal flux, percentage errors of the small and middle closures in the convective contribution, and largest real stability eigenvalue. Quadrature skew symmetry and momentum residuals are asserted.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 mantle.py`.

## Sources

[Official statement for PC-3262](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

- [Cooling models and the intermediate-lid gap](https://arxiv.org/pdf/2603.25232)
