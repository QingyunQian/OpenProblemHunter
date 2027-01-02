# When the first moment fixes the energy exponent under colored growth noise

PC-2726 · [KPZ multiplicative-noise universality class and critical exponent near viscous two-dimensionalization of thin-layer turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-002726/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

All positive integer moments have the first-moment exponent, including at finite temporal correlation in a bounded environment with a uniformly controlled annealed eigenfunction. Thus if the measured turbulent first-moment exponent near 2 persists and this closure applies, the energy exponent must be near 2 too. A separate gradient and noise covariance law tests the closure.

The annealed growth gap is essential. Its uniformity for a given Navier–Stokes background and the scalar reduction itself are not proved. The first-moment estimate is from the source, not a new exponent fit.

The energy and higher-moment exponents predicted by the positive scalar onset model, for spatial coloring and for a finite-memory environment. The estimates are uniform in box area given explicit annealed growth conditions.

## Uniform comparison without a scaling ansatz

Write $A_j=\mathbb E\overline{\phi^j}$, where the bar is normalized area. Consider a stationary positive branch, first on a periodic grid with a symmetric diffusive generator $D\Delta$ and cubic saturation $C>0$. No spatial independence is required. Suppose the growth field is $a+\zeta_i(e_t)$ in a stationary finite-state continuous-time Markov environment of generator $Q$, evolving independently of feedback from $\phi$. Allow arbitrary spatial patterns within each state. Put
$$
 \mathcal L h_i(e)=Qh_i(e)+D\Delta h_i(e)+(a+\zeta_i(e))h_i(e).
$$
Assume $\mathcal L h=\lambda h$, $1\le h\le R$, $\lambda\ge\delta>0$ and $a+\zeta\le B$ with constants independent of distance to onset and box size. This is the growing **first moment** of the linear system, distinct from almost-sure growth. A positive eigenvector is available by Perron theory in finite irreducible systems, but its uniform bounds are an additional condition.

Apply the joint generator to $\overline{h\phi}$. Summation by parts and stationarity give exactly
$$
 C\mathbb E\overline{h\phi^3}=\lambda\mathbb E\overline{h\phi}.
$$
The maximum principle gives $\phi\le L=\sqrt{B/C}$ on the stationary branch, by scalar logistic comparison from the remote past. Thus under size bias by $\phi$, the variable $\phi^2$ has mean at least $d=\delta/(CR)$, and the mass with $\phi\ge\sqrt{d/2}$ is at least $d/(2L^2)$. For every fixed real $m\ge1$,
$$
 \frac{d}{2L^2}(d/2)^{(m-1)/2} A_1\le A_m\le L^{m-1} A_1.
$$
The proof works with continuum diffusion as well for regular solutions and a regular eigenfunction. Hence once the constants are uniform there is no separate energy critical exponent to fit, even along joint limits of size and height. As an explicit colored case, a symmetric telegraph growth term $\pm b$ switching at rate $r$ uniformly across space has $\lambda=a-r+\sqrt{r^2+b^2}$ and $R=(\sqrt{r^2+b^2}+|b|)/r$, independent of size. The general argument does not require this spatial coherence.

## White in time, arbitrary spatial covariance

For the Stratonovich model with variance intensity $q$ at each grid point, Itô conversion and stationarity give
$$
 C A_3=(a+q/2)A_1,\qquad C A_{j+2}\le(a+jq/2) A_j,\quad j\ge1.
$$
Diffusion is dissipative by monotonicity of the power, with equality for the linear moment. Assume $a+q/2$ stays bounded strictly above zero and $a,q$ remain bounded. All odd positive integer moments are bounded above by constants times $A_1$ by induction. Interpolation gives the same upper bounds for intermediate orders. The first identity supplies the matching lower bound at order three. For $1<m<3$ interpolate order three between $m$ and five to obtain a lower bound at $m$. For $m>3$ interpolate three between one and $m$. This uses a fixed ultraviolet regularization, without a continuum space-white limit.

## Consequences for the proposed comparison

The turbulent data near Fig. 4 of the source suggest an exponent near two for the mean amplitude. Under the colored hypotheses this predicts $A_2/2$ and $A_4$ with the same power, and $A_4/A_2^2$ growing with the inverse power. A robust 1.7 for energy together with 2 for the first moment would falsify the uniform comparison. For the finite-memory model measure also
$$
 C A_4/A_2+D\mathbb E\overline{|\nabla\phi|^2}/A_2
 =a+\mathbb E\overline{\zeta\phi^2}/A_2 ,
$$
where the gradient denotes the diffusion Dirichlet form. The white counterpart has right side $a+q$. These identities follow by the squared-amplitude balance and distinguish a response-weighted correlation from the marginal noise spectrum. The physical vertical norm must be comparable in moments to the retained amplitude for transfer of this prediction.

## Verification

The logistic no-noise example has λ tending to zero at onset and distinct mean-field powers. It is excluded by the gap hypothesis. No independence between amplitude and current environment was used.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-2726](https://openrsi.foundation/openrsi-physics/commons/p/PC-002726/)

- [White and colored simulations, Eq. 5 and discussion of Fig. 4](https://arxiv.org/pdf/2102.03618)
