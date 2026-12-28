# A fixed-density surface term in disordered Vicsek wall pressure

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The bulk density in a strip of fixed particle count is itself a function of wall separation. This gives a test of the proposed exponential interpretation. Write $r$ for core density and $\rho$ for $N/(WL)$, where $W$ is the periodic length. Define the one-wall excess
$$
 \Gamma(r)=\int_0^\infty(\rho_{\rm wall}(y;r)-r)\,dy .
$$
Assume integrable one-wall profiles with smooth $r$ dependence, integrated two-wall remainder $o(1)$ and a contact pressure $p(r)$ whose fixed-core-density finite-width error is $o(1/L)$. Assume these errors uniform near $\rho$. Particle accounting and expansion give
$$
 \rho L=rL+2\Gamma(r)+o(1),\qquad
 P(L)-P(\infty)=-2p'(\rho)\Gamma(\rho)/L+o(1/L).
$$
Indeed $r\to\rho$ on the bulk branch and the first identity supplies the first-order shift. If the remainder is exponentially small, the displayed term still dominates unless its coefficient vanishes. **Integrated** depletion is needed. A dip in the first histogram bin does not suffice. Under positive compressibility of the collision pressure and negative excess the force is repulsive. A fixed-core-density simulation can test the direct residual separately.

One local closure giving the sign uses a coarse normal polarization $m$, with $\partial_t\rho=-v\partial_y m$ and $\partial_t m=-\lambda m-v\partial_y(\rho C)$, where $C$ is the local normal second moment of headings. This moment equation assumes relaxation toward zero polarization and drops higher alignment terms. Zero flux gives $\rho C=\text{constant}$. For $C=C_b(1+a e^{-y/\xi})$, $a>0$, the predicted excess is $-r\xi\log(1+a)$. This is a mechanism conditional on enhanced normal fluctuations, not a derivation of that enhancement from the nonlinear update.

## Full-noise control and strip calculation

At noise amplitude one, adding a fresh uniform angle on a complete circle gives independent uniform headings regardless of neighbors. Specular transport preserves the uniform phase measure. Thus $P=\rho v/\pi$ at every width (count every crossing), with no depletion. This rules out a strictly positive effect throughout the gas including this endpoint.

In the simulation the mean includes the tagged particle, noise is uniform on $[-\pi\eta,\pi\eta]$, positions advance with the new heading at speed 0.5 and the reflected normal component persists. Widths 4–48 use wall length 96 at $\rho=2$. The first half-unit layer is depleted at $\eta=0.6$ (e.g. 1.939 at width 24), while the middle half has density 2.013 there. At width 4 and 24 the pressure estimates are 0.32779 and 0.31952. At width 24 a density contrast from 1.8 to 2.2 gives an estimated derivative of 0.153 in core units. A linear fit against inverse width from width 8 gives a core density slope 0.107, predicting a pressure slope 0.0164, versus a directly fitted 0.0279. Restricting to 12 and above changes these to 0.0267 and 0.0159. The spread and block fluctuations are large enough that these numbers discriminate neither a unique coefficient nor the asymptotic form.

The code also tests complete randomization against $1/\pi$. Standard errors are descriptive across 12 successive time blocks and may understate uncertainty from slow modes. The asymptotic implication above needs an integrable excess and a sufficiently small direct remainder. Establishing them at the specified fixed noise for infinite walls remains open.
