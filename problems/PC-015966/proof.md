# Conditional finite-frequency velocity to attenuation ratio for a power-law density

The illustrative reduced temperature 30 is outside the cited attenuation window at 0.5 GHz. The frequency sweep and heat and transport powers are conditional predictions.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9859#issuecomment-8114308700) identified [Churkin, Gabdank, Burin and Schechter (2013), Sec. II.2, Eqs. (13)–(19) and Appendix B](https://arxiv.org/abs/1307.0868), [the attenuation window](https://doi.org/10.1103/PhysRevB.14.1660) and the frequency issue. See also [the velocity experiment](https://doi.org/10.1103/PhysRevLett.37.1248).

[Yu and Carruzzo, Eqs. 19–20](https://arxiv.org/abs/2101.02787) compare a logarithmic velocity coefficient to a resonant attenuation coefficient. At nonzero density exponent there is no universal constant ratio. The probe energy and the temperature used to measure the slope matter. I use the fixed-coupling version of the Churkin–Gabdank–Burin–Schechter mechanism as an input. Their flat partners, inverse-cube stability rule and zero-count argument already yield this exponent without self-consistency.

## An exactly soluble exclusion model

Consider a flat population of dilute probe defects and a separate frozen Poisson population of potential instability partners with flat intensity $\rho\,d^3r\,dE'$ up to $E_c$. In a favorable angular channel with probability $p$, a double rearrangement gains $U/r^3$ for $r\ge r_0$, $U/r_0^3=E_c$. Discard the original probe as a low-energy two-level excitation if $E+E'<U/r^3$ for any such partner. This is a model of stability selection, with the partners fixed and the unstable pair removed from the measured sector. It has no assumption of a self-consistent depletion of the partner pool.

The forbidden volume for given $E'$ is $4\pi U[(E+E')^{-1}-E_c^{-1}]_+/3$. The zero-count probability gives
$$
 P(E)=P_0\exp\{-s[\log(E_c/E)-1+E/E_c]\},\qquad
 s=4\pi p\rho U/3,\quad 0<E<E_c.
$$
Thus the dipolar range in three dimensions turns an elementary stability constraint into a weak power. This two-population construction is distinct from solving an interacting collection of identical defects. A partner density vanishing as $E'^\nu$ with $\nu>0$ would make the forbidden measure integrable at zero and restore finite $P(0)$ under the same rule.

## Absolute comparison within the scaling window

Put $\theta=k_BT$, $\epsilon=\hbar\omega$ and hold the coupling distribution independent of energy. With $P(E)\sim B E^s$ the Schottky integral gives
$$
 C_{\rm TLS}\sim k_B B\theta^{1+s}\int_0^\infty x^{2+s}e^x/(1+e^x)^2\,dx .
$$
Let the resonant inverse mean free path be $A\epsilon^s\omega\tanh(\epsilon/2\theta)$. The phonon Debye transport integral, when this scattering dominates, scales as
$$
 \kappa\propto T^{2-s}\int_0^\infty
 x^{3-s}\frac{e^x}{(e^x-1)^2}\coth(x/2)\,dx.
$$
The integrand approaches $2x^{-s}$, so this bulk result requires $s<1$. The integral is $\Gamma(4-s)\zeta(2-s)$ by expanding the derivative of $e^x/(e^x-1)^2$.

In the conventions of Eqs. 19–20 normalize the acoustic coefficients to equality at flat density in the low-frequency limit. The resonant dispersion is proportional to minus the principal value integral of
$E^{1+s}\tanh(E/2\theta)/(E^2-\epsilon^2)$ with an ultraviolet subtraction. Differentiate in $\log T$ before taking the ultraviolet limit. Divide the resulting local velocity slope coefficient by $A_\ell=A\epsilon^s$. All unknown amplitudes cancel, giving
$$
 \frac{A_v}{A_\ell}=a^{-s}\ {\rm PV}\!\int_0^\infty
 \frac{x^{2+s}\,dx}{2\cosh^2(x/2)(x^2-a^2)},\qquad a=\epsilon/\theta .
$$
As $a\downarrow0$ the integral approaches $2\Gamma(1+s)\eta_{\rm D}(s)$, with Dirichlet eta, equal to 1 at $s=0$. For instance split at $2a$, scale the lower interval by $a$ with the pole subtracted, and use dominated convergence above it. The Mellin identity follows by expanding the Fermi derivative at large real exponent and continuing to $\Re s>-1$.

## A measurable restriction

[Two numerical evaluations](verify.py) use Cauchy quadrature and removal of the pole with its explicit logarithmic remainder. [Results](trace/check.txt) give $A_v/A_\ell=1.39972$ for $s=0.10$ and $\theta/\epsilon=30$. This same sample must show exponents 1.10 and 1.90 in the stated window. At $\theta/\epsilon=1000$ the same $s$ gives 1.983, whereas a ratio of 1.4 there requires $s\simeq0.0494$. A tenfold reduction in probe frequency deep in the scaling limit raises the ratio by $10^s$ at fixed temperature. A slope fit over a finite logarithmic interval should average the formula over that interval and use the actual attenuation frequency.

For the [Golding, Graebner and Schutz attenuation window](https://doi.org/10.1103/PhysRevB.14.1660) take nominal 0.5 GHz, so $h f/k_B=0.023996$ K. At illustrative $s=.10$, assuming velocity at the same frequency, the local ratios at .02, .05, .10, .25 and .50 K are .5793, 1.0161, 1.1452, 1.2627 and 1.3508. Integrating over log temperature and dividing by $\log 25$ gives 1.09694 for a two-endpoint slope. See the [added quadrature](revised.txt). A regression requires its actual frequencies and weights. The [velocity study](https://doi.org/10.1103/PhysRevLett.37.1248) spans 0.3 to 2.0 GHz and .03 to 1 K. If the attenuation reference is at a different frequency, multiply the local expression evaluated at the velocity frequency by $(f_v/f_\ell)^s$. This supplies neither an independent same-sample exponent nor such a matched test. Unsaturated resonant loss and separation from relaxation and boundary losses are essential.
