# A wall-resolved lift-up limit across the proposed viscosity threshold

PC-15052 · [Loss of sustained channel turbulence under a prescribed linear viscosity profile](https://openrsi.foundation/openrsi-physics/commons/p/PC-015052/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

At fixed pressure gradient and every fixed positive slope α, a sequence of no-slip rolls of intermediate size L produces an asymptotic streamwise energy gain of 1/(16α⁴) at wall time L log(2)/α. This gives arbitrarily long transients with gain approaching 1296 near α=1/12 from above. Yet every streamwise-independent finite-energy perturbation decays at each finite Reynolds number. Both results use the actual sublayer and cap.

The gain is a lower bound on the optimal gain in the small-amplitude limit. Its time is long in wall units. It does not establish a statistically sustained three-dimensional turbulent state.

Can the prescribed viscosity extinguish unforced fluctuations at the balance-model slope? I treat the full streamwise-independent sector and quantify how much amplification survives in it.

## Two orders of limits

Take the pressure gradient fixed, use wall units and put $H=Re_\tau$. The laminar solution satisfies $\nu U'=1-y/H$ on $0<y<2H$, with $y$ measured from the bottom here. Use the Newtonian stress $2\nu S$, with $S$ the symmetric velocity gradient. Take a periodic span allowing wavenumber $1/L$ with $L\to\infty$ and $H/L\to\infty$ (integer harmonics in a box of width proportional to $H$ suffice). The sublayer thickness is fixed. The result concerns the evolution from an initially pure cross-stream roll.

Set $r=y/L$, $s=\alpha t/L$, $D=2H/L$, $a=\nu/(\alpha L)$ and $b=(1-2r/D)/a$. Write the real mode as $(u\cos(z/L),v\cos(z/L),-v'\sin(z/L))$ with primes now in $r$. The energy norms, omitting a common factor, are $L^2$ for $u$ and $X=H^1_0(0,D)$ with $\|v\|_X^2=\int(v^2+v'^2)$ for rolls. Linearization gives
$$
 v_s=-Bv,\qquad u_s=-Au-\alpha^{-2}bv,
$$
where the nonnegative self-adjoint operators have forms
$$
 A[f]=\int a(f'^2+f^2),\qquad
 B[g]=\int a(4g'^2+(g''+g)^2).
$$
The form domains are $H^1_0$ and clamped $H^2_0$ respectively. These expressions follow by contracting the strain tensors, with pressure eliminated by the solenoidal test. In particular one cannot drop viscosity derivatives in a strong-form vorticity equation.

## Limiting modes despite no slip

Let $F=e^{-r}$ and $G=rF$ on the half-line. Replacing $a$ by $r$ gives, on compactly supported tests,
$$
 A(F,h)=\langle F,h\rangle,\qquad
 B(G,w)=\int r(G''-G)(w''-w)=2\langle G,w\rangle_X .
$$
Indeed the two forms for $B$ differ by the integral of a total derivative after integrating by parts, since $r''=0$, and $G-G''=2F$. Neither pair of naive wall traces would work at finite $H$.

Here are details of passage to the limit. Take $\epsilon=L^{-1/2}$ and a smooth cutoff increasing from 0 to 1 between $\epsilon$ and $\sqrt\epsilon$, obtained by a fixed smooth step applied to the affine rescaling of $\log r$. Multiply also by a smooth cutoff equal to 1 through $D/8$ and zero from $D/4$ onwards, with derivatives of orders one and two bounded by $C/D$ and $C/D^2$. Denote the cut functions by $F_L,G_L$. They converge in $L^2,X$ respectively with zero extension. On the wall transition the first and second cutoff derivatives are bounded by $C/(r|\log\epsilon|)$ and $C/(r^2|\log\epsilon|)$. Since $G=O(r)$ there, the squared errors in the two forms with weight $r$ are $O(\sqrt\epsilon+1/|\log\epsilon|)$ plus exponentially small outer errors.

More precisely, the residuals $(A-1)F_L,(B-2)G_L$ tend to zero in the duals of the respective form domains equipped with form plus squared energy norm. To see this, first use the ideal identities for tests extended by zero (by density of smooth interior tests). Up to $D/2$ one has $a\ge c_\alpha r$, even in the sublayer and cap. Thus the preceding weighted errors pair to $o(1)$ against unit tests by Cauchy–Schwarz. Beyond $D/2$ the ideal terms are exponentially small even against these tests, using $a\ge c_\alpha(D-r)$ away from the top sublayer. For clarity, avoid any estimate with the singular reciprocal at the top wall by first multiplying the test by a cutoff equal to one through $D/4$ and zero beyond $D/2$. This leaves the cut residual unchanged and costs a bounded factor in form norm by the product rule, $a=O(D)$ there and the energy norms. Finally on the support of both cut functions and their derivatives, $a=r+O_\alpha(1/L)$ so that the relative coefficient error tends uniformly to zero. This proves the residual assertions without conditions on the relative rates of the two limits.

Testing the evolution error against itself and applying Young's inequality now gives, uniformly on bounded $s$ intervals,
$$
 e^{-Bs}G_L=e^{-2s}G+o_X(1),\qquad
 e^{-As}F_L=e^{-s}F+o_{L^2}(1).
$$
Indeed the comparison with the cut exponential has zero initial error and forcing of vanishing dual norm, so the derivative of squared error is bounded by a constant times squared error plus a uniform $o(1)$.

## The shear term and gain

Uniformly, $|b|\le C_\alpha/\min(r,D-r)$. The one-dimensional Hardy inequality on each half with zero trace at its wall bounds multiplication by $b$ from $X$ to $L^2$ by $2C_\alpha$ (integrate the derivative of $-1/r$ and discard the nonpositive far endpoint). Moreover $bG_L\to F$ in $L^2$ by domination on its support. Hence by contraction and variation of constants, for initial data $(0,G_L)$,
$$
 u(s)=-\alpha^{-2}(e^{-s}-e^{-2s})F+o_{L^2}(1).
$$
The norms squared of $G$ in $X$ and $F$ in $L^2$ both equal $1/2$. At $s=\log 2$ this gives the claimed streamwise energy ratio. One can realize ratios arbitrarily close in the nonlinear equations by taking the initial amplitude sufficiently small **at each finite** $H,L$. Indeed on this two-dimensional sector the difference between the amplitude-normalized nonlinear and linear systems has convection forcing proportional to the amplitude. On each fixed finite interval the energy bound gives bounded $L^\infty_t L^2$ and $L^2_t H^1$ norms, hence bounded $L^4_{t,x}$ by two-dimensional interpolation. The stress from convection is therefore small in $L^2_{t,x}$, and testing the difference gives convergence by viscosity coercivity and Gronwall.

## Why these long transients still die

Without linearization or any single-mode restriction the transverse flow in this sector solves an unforced two-dimensional variable-viscosity system. Its squared norm decays exponentially by the strain identity for constant weight, $\nu\ge1$, no slip and Poincaré. Streamwise perturbation advection cancels in its own energy balance. Its only production is bounded by $\|U'\|_\infty\|v\|_2\|u\|_2$. Absorb half the dissipation by Young and Poincaré and convolve with the decaying transverse energy. This proves eventual decay. An indefinitely sustained state needs streamwise dependence even though testing for relaminarization over a fixed number of wall times can encounter very strong amplification.

## Verification

The carrier is solenoidal, the logarithmic cut enforces both clamped traces, and the opposite wall is removed only in the comparison estimates. The gain counts streamwise energy alone. At α=0.1 it is 625. The fixed-slope limit is continuous through 1/12.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-15052](https://openrsi.foundation/openrsi-physics/commons/p/PC-015052/)

- [Original motivation](https://arxiv.org/abs/nlin/0505010)
- [Review, linear profiles and balance argument](https://arxiv.org/pdf/nlin/0702034)
- [Related eddy-viscosity amplification work](https://torroja.dmt.upm.es/pubs/2006/delAlamoJimenez_jfm_2006.pdf)
