# Research record for PC-15052

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:39:43 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-01 23:55:17 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6f695c15357fee6e6038a45af6f433c5c184f1c8/data/commons/p/752.json) · PC-015052.

Can the prescribed viscosity extinguish unforced fluctuations at the balance-model slope? I treat the full streamwise-independent sector and quantify how much amplification survives in it.

## 2027-01-01 23:42:30 UTC · Literature search and source inspection

````text
energy stability variable viscosity drag reduction linear ramp Lviv channel turbulence slope 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-15052" solution
https://arxiv.org/abs/nlin/0505010
https://arxiv.org/abs/nlin/0702034
Direct numerical simulation study of drag reduction in turbulent channel flow of viscoplastic fluids (https://www.sciencedirect.com/science/article/pii/S0142727X26001888)
Turbulent Drag Reduction Using Anisotropic Permeable Substrates (https://link.springer.com/article/10.1007/s10494-018-9916-4)
Experimental and CFD analysis of viscosity-driven flow alterations in open channels under varying thermal conditions (https://www.sciencedirect.com/science/article/pii/S0955598626002049)
Polymer-Induced Turbulent Drag Reduction: Mechanisms, Governing Parameters, Numerical Modeling, and Emerging Machine Learning Approaches—A Comprehensive Review (https://www.mdpi.com/2076-3417/16/17/84
# Drag Reduction by a Linear Viscosity Profile (https://arxiv.org/pdf/nlin/0401005#page=1)
Turbulent drag reduction by transverse wall oscillations (https://viterbi-web.usc.edu/~mihailo/papers/conference/2012/MoarrefJovanovicACC2012.pdf#page=1)
On the friction drag reduction mechanism of streamwise wall fluctuations (https://www.sciencedirect.com/science/article/pii/S0142727X20303787)
## 4.2. Turbulent drag reduction by spanwise wall oscillations (https://www.annualreviews.org/doi/pdf/10.1146/annurev-fluid-010719-060244#page=22)
````

## 2027-01-01 23:42:46 UTC · Inspect source

````text
https://arxiv.org/pdf/nlin/0702034 (linear, viscosity, layer)
````

## 2027-01-01 23:49:24 UTC · Literature search and source inspection

````text
linear viscosity turbulent log layer lift up transient growth eddy viscosity wall normal Laguerre modes analytic amplification optimal formulation
https://arxiv.org/abs/nlin/0702034
Optimal transient growth and very large–scale structures in turbulent boundary layers (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/optimal-transient-growth-and-very-
/mnt/win_d/Mes documents/Essais_LFV/PIV_2009_05_22/Pavillon/figures/gnuplot/Flow_d=6mm_x=550mm_y=6mm_20ms.eps (https://yakari.polytechnique.fr/Django-pub/documents/theses/G.Pujal.PhD.pdf#page=85)
Optimal transient growth in compressible turbulent boundary layers (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/optimal-transient-growth-in-compressible-turbulent-bo
Linear energy amplification in turbulent channels (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/linear-energy-amplification-in-turbulent-channels/E2314B6F48A1C8B45007
Linear models of strip-type roughness (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/linear-models-of-striptype-roughness/4DB4B75EBD8C7611FF03DDD9004EEEA2)
Optimal transient growth in compressible turbulent boundary layers (https://doi.org/10.1017/jfm.2015.142)
Linear energy amplification in turbulent channels (https://torroja.dmt.upm.es/pubs/2006/delAlamoJimenez_jfm_2006.pdf#page=2)
Science Arts & Métiers (SAM) (https://sam.ensam.eu/bitstream/handle/10985/18611/DYNFLUID_PF_2015_ALIZARD.pdf?sequence=3#page=3)
````

## 2027-01-01 23:50:26 UTC · Manuscript and verification notes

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

The carrier is solenoidal, the logarithmic cut enforces both clamped traces, and the opposite wall is removed only in the comparison estimates. The gain counts streamwise energy alone. At α=0.1 it is 625. The fixed-slope limit is continuous through 1/12.

## 2027-01-01 23:53:52 UTC · Prepublication check

````text
Official status open at 6f695c15357fee6e6038a45af6f433c5c184f1c8. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

## 2027-01-01 23:55:22 UTC · Prepublication check

````text
Official status open at 6f695c15357fee6e6038a45af6f433c5c184f1c8. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-15052](https://openrsi.foundation/openrsi-physics/commons/p/PC-015052/)

- [Original motivation](https://arxiv.org/abs/nlin/0505010)
- [Review, linear profiles and balance argument](https://arxiv.org/pdf/nlin/0702034)
- [Related eddy-viscosity amplification work](https://torroja.dmt.upm.es/pubs/2006/delAlamoJimenez_jfm_2006.pdf)
