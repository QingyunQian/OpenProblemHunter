# Moving the reduced boson peak at fixed quartic tail and fixed pinching stiffness

[PC-3256 · Quantitative relationship between the characteristic frequency of quasilocalized excitations and the boson peak frequency](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3256) · Partial result

## A shape degree of freedom

Set the cutoff to one. The bare excess density on $0<w<1$ is
$$g_e(w)=Aw^4(1-w^2)^2[1+eP(w^2)],\quad P(x)=x(x^3+c_2x^2+c_1x+c_0).$$
Take $|e|<1/\max|P|$. Fix the coefficients by
$$\int_0^1 w^{2j}(1-w^2)^2 P(w^2)\,dw=0,\quad j=0,1,2.$$
This is a positive Gram system for a monic cubic with weight $x^{1/2}(1-x)^2$. It preserves mode count and both $M_j=\int g_e(w)w^{-j}dw$ for $j=2,4$. For a normalized force dipole with equal squared overlap per excess mode the stiffness of the relaxed displacement $H^{-1}f$ is $f^T H^{-1}f/(f^T H^{-2}f)=M_2/M_4$. This specifies precisely which pinching proxy is held fixed.

In a constant Debye background the maximum of the reduced excess is at $x=w^2=1/3$ for $e=0$, whereas the intrinsic maximum is at $1/2$. In general for $x^p(1-x)^2(1+eP(x))$ the stationary point $x_p=p/(p+2)$ moves at rate
$$x'_p(0)=P'(x_p)/[p/x_p^2+2/(1-x_p)^2].$$
Both derivatives are nonzero by the rational check. Strict interior maxima persist for sufficiently small perturbations by compactness and negative second derivative.

## Include avoided splitting

Pair each excess oscillator with one acoustic mode of the same bare frequency. This is possible by choosing Debye density $Dw^2$ on $[0,2]$ sufficiently large to contain $g_e$. On each pair put the squared-frequency block $w^2[[1,t],[t,1]]$ for fixed $0<t<1$. Retain the unpaired acoustic density unchanged and let the probe act on the bare excess coordinate. The two hybrid frequencies are $a_\pm w$ with $a_\pm=\sqrt{1\pm t}$. The response moments acquire constant factors $(a_+^{-j}+a_-^{-j})/2$, independent of $e$. The total excess over Debye becomes
$$\sum_\pm g_e(w/a_\pm)/a_\pm-g_e(w),$$
with densities extended by zero. Its quartic coefficient is $A(\sum_\pm a_\pm^{-5}-1)$, also fixed. After reduction by $w^2$ this converges uniformly to the unsplit reduced excess as $t\to0$, with smooth convergence near its strict maximum. The implicit derivative in $e$ thus remains nonzero for every sufficiently small fixed positive splitting. The example distinguishes a shape constraint needed to predict the peak from a measurement of one response scale.

## Scope

This is a counterexample to inference from those inputs alone within a harmonic spectral model. It does not demonstrate a particular interatomic glass or exclude tighter relations in a restricted ensemble.

## Sources

- [Lerner and Bouchbinder, Low-energy quasilocalized excitations](https://arxiv.org/abs/2108.13859)
- [Boson peak in the vibrational spectra of glasses](https://doi.org/10.1103/PhysRevResearch.6.023053)
