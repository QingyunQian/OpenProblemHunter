# One exponent, three thermal and acoustic tests

[Yu and Carruzzo, Eqs. 19–20](https://arxiv.org/abs/2101.02787) compare a logarithmic velocity coefficient to a resonant attenuation coefficient. At nonzero density exponent there is no universal constant ratio. The probe energy and the temperature used to measure the slope matter. I give an explicit mechanism and a consistency test.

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

This explains how the three deviations can coexist and gives a falsification test beyond their signs. It requires equilibrated active probes, unsaturated resonant absorption and separation of relaxation, boundary and other phonon losses. A measured mismatch without those controls does not uniquely identify a microscopic origin, nor is the illustrative reduced frequency assigned to a particular experiment.
