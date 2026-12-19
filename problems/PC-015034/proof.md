# All-orders phase average and a finite-band error bound for a reflective EMRI cavity

[PC-15034 · Identifying frequency-dependent surface reflectivity from tidal heating in extreme mass-ratio inspirals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15034) · Partial result

## Flux conventions

Take a circular equatorial inspiral parameterized by increasing orbital frequency $s=\Omega$. For a harmonic $\omega=m\Omega>0$ use amplitudes normalized to absolute energy flux. Set $k=\omega-m\Omega_s$ for surface rotation $\Omega_s$. For example let the surface amplitude be $\rho e^{i\psi}$ with $\rho=\exp(-|k|/(2T))$ in consistent frequency units. Let $r$ be the magnitude of the inner barrier reflection amplitude, $b=r\rho<1$, and $z=\exp(i\theta)$ with $\theta$ the full round-trip phase including $\psi$ and barrier phase. The direct infinity amplitude is $A$, and the first return is $Cz$, where $C$ includes the remaining relative phase and one factor of $\rho$. Sum the geometric series in a quasi-stationary approximation. Cavity build-up must be fast compared with the time to sweep a linewidth.

For signed Kerr inner flux $H$ and other smooth losses $F_0$,
$$F_s=\frac{H(1-\rho^2)}{|1-bz|^2},\qquad \dot J_s=\frac m\omega F_s,\qquad F=F_0+\left|A+\frac{Cz}{1-bz}\right|^2+F_s.$$
The angular momentum relation follows from the common azimuth and time dependence of the mode. These are surface gains and total orbital loss respectively. For $H$ of sign $k$, the co-rotating power $F_s-\Omega_s\dot J_s$ is nonnegative even in superradiance. The no-reflection flux is $K=F_0+|A|^2+H$. The single-pass surface factor alone misses both resonant buildup and infinity interference.

## Exact rapid-phase limit

Put $U=C-bA$, $D=F_0(1+b^2)+|A|^2+|U|^2+H(1-\rho^2)$ and $E=A^*U-bF_0$. Then
$$F=\frac{D+2\Re(Ez)}{1+b^2-2b\cos\theta}.$$
Require $D>2|E|$ throughout. With $\Delta=\sqrt{D^2-4|E|^2}$ the uniform phase mean is
$$M=\langle1/F\rangle=\frac{1+b^2}{\Delta}+\frac{4b\Re E}{\Delta(D+\Delta)}.$$
Indeed, rotate the angle by the argument of $E$. The tangent half-angle substitution gives mean reciprocal numerator $1/\Delta$. The sine moment vanishes and the cosine moment in the rotated frame is $(1-D/\Delta)/(2|E|)$. Rationalization gives the displayed expression, also regular at $E=0$.

For a lossless barrier with signed flux conservation impose $|C|^2=H\rho^2(1-r^2)$, allowing $H<0,r>1$. Averaging the geometric series gives
$$\langle F\rangle=F_0+|A|^2+\frac{|C|^2+H(1-\rho^2)}{1-b^2}=K.$$
Thus $M-1/K=\langle(F-K)^2/F\rangle/K^2$ exactly. This is positive except for constant flux, where $D=K(1+b^2)$ and $E=-Kb$. The quadratic expansion recovers the secular mechanism of Sago and Tanaka. The formula retains higher powers up to the stability and positive-loss boundaries.

## Finite-band and refit test

Write $W=-s\,dE_{\rm orb}/ds>0$. Balance gives $d\Phi/ds=W/F$. Compare phases at the same frequency, with a common starting phase. Integrate $W(M-1/K)$ for the secular excess. For smooth coefficients and $\theta=L\phi(s)$ with $|\phi'|>0$, define the periodic primitive
$$P(s,t)=\int_0^t W(s)[1/F(s,u)-M(s)]\,du.$$
On any subinterval of a band of length $B$ the phase approximation error is bounded by
$$\epsilon=\frac{2\|P/\phi'\|_\infty+B\|\partial_s(P/\phi')\|_\infty}{L}.$$
The derivative is at fixed angle. Differentiate $P(s,L\phi(s))/\phi'(s)$ along the orbit and integrate. The constants can grow near sharp resonances. With constant coefficients and linear phase the derivative term vanishes and the error is zero on whole periods. No estimate is asserted for a stationary phase point or a transient cavity.

At $N$ samples let $R$ whiten phase errors and project orthogonally off the whitened Kerr phase derivatives including masses, spin, orbital initial conditions, epoch and phase. For secular excess vector $d$, the best local residual norm lies within $\sqrt{N}\|R\|_2\epsilon$ of $\|Rd\|_2$ by the triangle inequality. Compare both endpoints to a chosen detection threshold. This test can leave an inconclusive band. The sign before refitting alone gives no detection guarantee.

The check sets $m=2,\Omega_s=1,T=0.5$, sweeps $\Omega$ from 0.5 to 0.9, and checks signed exchange, both exact averages, and phase residuals after removing a quadratic trend. It also verifies the primitive bound at fixed frequency with a nonintegral number of cycles.

## Scope

This treats an equilibrated circular equatorial harmonic away from floating orbits. It requires scattering data and detector derivatives to evaluate a real system. The superradiant check uses synthetic flux-normalized coefficients and a polynomial nuisance fit, with no LISA sensitivity claim.

## Sources

- [Sago and Tanaka, Oscillations in the EMRI gravitational wave phase correction as a probe of reflective boundary of the central black hole](https://arxiv.org/abs/2106.07123)
- [Xia et al., Bayesian inference for tidal heating with extreme mass ratio inspirals, Eqs. (8) and (9)](https://arxiv.org/abs/2602.11039)
