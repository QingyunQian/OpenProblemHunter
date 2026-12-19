# A regular-cap fold with a scalar determinant test

Here are sufficient conditions. They allow arbitrary higher even couplings. Use Planck units, an analytic reflection-symmetric potential about $\phi_c$, $V_c=3H^2>0$, $m^2=V''_c\ge0$, and final scalar value $\phi_c$. Select the local saddle sector described below, with a regular scalar cap (free initial value and vanishing flux). Work semiclassically through the first turning point, on bounded intervals of the expanding branch. Reflection ensures zero transverse phase **and** amplitude derivatives there for a symmetric contour and measure.

Use $q=a^2$, metric lapse $N/\sqrt q$ on $[0,1]$ and divide the Einstein action by $6\pi^2$, writing $h$ for Planck's constant in the reduced action. On the constant scalar history use
$$ S=\int_0^1[-\dot q^2/(4N)+N(1-H^2q)]dt +p_0 q(0),\quad p_0=-i.$$
Fix $q(1)=q_f$. The initial boundary term imposes $p(0)=p_0$ with $p=-\dot q/(2N)$. Thus $p(1)=p_0-H^2N=-u$. At stationary lapse $p^2+1=H^2q$, implying $q(0)=0$ with regular cap slope. The reduced action after integrating the quadratic history satisfies $\partial_NS=p(1)^2+1-H^2q_f$ by the constant Hamiltonian. With $x=H^2q_f-1$,
$$S=(u^3/3-xu-2i/3)/H^2,$$
using $S(0)=p_0q_f$ at zero lapse.

Use the Airy cycle for $\exp(iS/h)$ in $u$, entering from argument $5\pi/6$ and leaving at $\pi/6$. Equivalently continue the upper imaginary saddle thimble from $x<0$ with the real Airy prescription, taking only this fold sector and its regular scalar fluctuation contour. This specifies the thimble combination locally, excluding independent remote scalar saddles. The reduced integral with constant weight is proportional to $\mathrm{Ai}(-x/(hH^2)^{2/3})$. For $-1<x<0$ the decaying Airy saddle has $u=i\sqrt{-x}$, a Euclidean small cap. At zero the two saddles coalesce. For $x>0$ there are two stationary contributions with $u=\pm\sqrt{x}$. This is a turning-point change of asymptotics, with a smooth uniform integral. A different lapse cycle need not give the same coefficients.

## Why the homogeneous scalar does not spoil the fold

The Hessian splits by reflection. The regular Jacobi solution normalized to unity at the pole satisfies
$$(a^3 f')'=m^2 a^3f,\quad a=H^{-1}\sin(H\tau),\quad f'(0)=0.$$
Primes denote Euclidean proper time. Until the equator $f\ge1$ and $f'>0$ for $m^2>0$, by integration up to any putative first failure. At $m=0$ it is constant. Continue from the equator with $\tau=\pi/(2H)+it$. For positive mass the conserved $a^3\operatorname{Im}(\bar f\dot f)$ is nonzero because the initial value is positive real and velocity positive imaginary. Therefore $f$ cannot vanish anywhere on the real Lorentzian segment, or its conjugate. This rules out a second zero mode with fixed final scalar. In a saddle expansion with a smooth nonvanishing measure the regular scalar Gaussian contributes a smooth nonzero weight near the fold (Jacobi determinant proportional to $f$ up to regular normalization). Equivalently use the regular scalar initial value as shooting parameter. Its derivative to final value is $f\ne0$, so the implicit function theorem eliminates it locally. Higher even derivatives cannot alter the classical fold. This reasoning only needs the local regular saddle reduction, not off-shell regularity of every history at every complex lapse.

## Classicality

For the expanding branch $u>0$, $\partial_{q_f}(S_{\rm real}/h)=-\sqrt{x}/h$. Its real momentum solves the constraint and $da/dt_{\rm proper}=\sqrt{H^2a^2-1}$, giving $a=H^{-1}\cosh(Ht_{\rm proper})$, $\phi=\phi_c$. The branch amplitude has the form constant times $x^{-1/4}|w(u)|$ to leading order. With $|\partial_u\log |w||\le M$ on the chosen compact segment, the ratio of log-amplitude to phase gradients is bounded at this order by
$$hH^2[1/(4x^{3/2})+M/(2x)].$$
It tends to zero uniformly away from the fold, with the usual smooth stationary phase corrections there. Require this quantity small and $x\gg(hH^2)^{2/3}$. No such classicality assertion is made inside the Airy layer or for the phase of the entire real standing wave. The test checks the constraint, cap closure and scale dependence of the first term.

## Scope, attribution and extra scalar modes

The regular $p_0=-i$ cap, de Sitter saddles and fold are prior ingredients of [Di Tucci and Lehners](https://arxiv.org/abs/1903.06757). The classicality test uses the WKB comparison of [Hartle, Hawking and Hertog](https://arxiv.org/abs/0803.1663). Here the Wronskian test checks when the scalar determinant adds no second zero mode. The background is pure de Sitter. The final scalar is a stationary point with nonnegative Hessian and higher even couplings do not enter this order. Generic rolling data are outside the calculation.

The same check extends mode by mode to a finite number of free spectators and fixed angular cutoffs on the three-sphere. Diagonalize their constant nonnegative mass matrix orthogonally. A harmonic of degree $l$ then has Euclidean equation
$$
 (a^3 f')'=a^3[m^2+l(l+2)/a^2] f .
$$
Choose the regular solution with positive leading coefficient $f\sim\tau^l$ at the pole. Its flux vanishes there. For $l>0$ the integrand is strictly positive as long as $f>0$, so $f,f'$ are positive up to the equator. The continuation has conserved nonzero current exactly as above. In a massless constant harmonic the regular solution stays constant. Thus no retained mode supplies a zero, including for the angular excitations of a massless spectator. This argument does not construct a determinant after removing the cutoff or address metric backreaction.
