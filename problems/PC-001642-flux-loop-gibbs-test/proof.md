# A conditional-transfer criterion for large-scale Gibbs behavior

I give sufficient quantitative regimes and exact rejection tests. The ingredients are measurable in a Galerkin simulation or can be bounded by a closure. There is no universal forcing wave number at which vanishing mean flux by itself enforces a Gibbs law.

## Low-mode balance

Use independent real velocity coordinates $x$ for the unforced band $|k|\le k_0<k_f$ of a Galerkin fluid. Let $B$ be the inviscid interactions internal to the retained truncation. Assume $\nabla\cdot B=0$ and $B\cdot Ax=0$, where the positive matrix $A$ defines the chosen combination of quadratic invariants. For example in 2D the canonical precision is $\alpha+\beta |k|^2$ per energy-normalized real coordinate. The target $g\propto\exp(-x^TAx/2)$ includes enhanced gravest modes near the canonical normalizability boundary. Work away from singular measures.

In a smooth stationary distribution $p$ denote by $T(x)$ the conditional mean force from all remaining triads and any nonthermal drive, and by $-\Gamma x$ the drag. If white forcing in this band has covariance rate $2D_0$, then
$$\nabla\cdot[(B+T-\Gamma x)p-D_0\nabla p]=0.$$
This follows by testing the full dynamics against functions of $x$ alone; no Markov approximation of its paths is needed. The same identity holds with $D_0=0$. To handle transfer that acts like an effective bath, choose a constant $D>0$ and write
$$T-\Gamma x=(D-D_0)\nabla\log p-D A x+J+R,\qquad \nabla\cdot(gJ)=0.$$
This is an estimable decomposition; the score term cannot simply be assumed from the energy flux. A stirring closure can instead supply drift and diffusivity with a residual in the stationary current. For directly thermalized modes choose $D=D_0$. Nonzero circulation $J$ is allowed.

## Error bound

With $\ell=\log(p/g)$, test the divergence equation by $\ell$, assuming sufficient decay or using convergent cutoff integrals. The terms $B+J$ drop by integration by parts against $g\nabla(p/g)$. Thus
$$I_D=E_p|\nabla\ell|_D^2=E_p R\cdot\nabla\ell\le E_p|R|_{D^{-1}}^2=:e^2$$
where the final inequality uses Cauchy–Schwarz and division by $\sqrt{I_D}$. Put $\lambda=\lambda_{\min}(A^{1/2}DA^{1/2})$. Gaussian log-Sobolev after whitening and Pinsker yield
$$D_{\rm KL}(p\|g)\le e^2/(2\lambda),\qquad d_{\rm TV}\le e/(2\sqrt\lambda).$$
Thus all mode histograms including joint amplitudes obey an explicit tolerance. For spectral energies put $Y=A^{1/2}x$. For any unit vector $v$, integration by parts gives $|E(v\cdot Y)^2-1|\le(e/\sqrt\lambda)\sqrt{E(v\cdot Y)^2}$ using the whitened score difference. This also bounds shell sums by adding the component estimates. A fitted normalizable Gibbs law can be rejected by violations beyond statistical uncertainty. Exact invariant density follows for zero residual; exact invariance of a proposed $g$ with a specified autonomous generator needs uniqueness of its stationary law to identify the observed state.

## Regimes and countertest

* Fluctuation-dissipation forcing and damping matched to $A$ throughout a truncation preserve $g$ exactly even with nonlinear transfer. Thermalization on only a subset suffices for invariance when noise and damping both vanish on its complement and the whole inviscid field preserves $g$. Uniqueness then needs a separate mixing condition.
* Suppose on a fixed low band the eliminated current after conditional averaging equals that of a matched bath plus an $L^2(D^{-1},p)$ error bounded by $C(k_0/k_f)^s$, $s>0$. Additional unmatched linear drag costs at most $\|D^{-1/2}\Gamma_{\rm extra}\|(E|x|^2)^{1/2}$. The sum must be small compared with $\sqrt\lambda$. This quantifies the needed separation and damping and exposes the loss of control near a condensate or when noise vanishes. The power law is a testable input, not inferred from separation alone. With no direct forcing, estimating a score can itself require extensive data.
* For a countertest use two equally normalized modes with damping one and effective independent baths $D=\mathrm{diag}(1+c,1-c)$, $0<c<1$. Their stationary variances are $1\pm c$. The total stochastic energy current relative to a unit bath cancels, but no common temperature predicts the two modes. More explicitly let an eliminated driver supply drift $(c,-c)$ componentwise **times** $x$ with coefficients adjusted to $c/(1+c),-c/(1-c)$ and use unit diffusion instead. The two conditional works are exactly $+c,-c$, with the same stationary variances. This is a reduced flux-loop example. A coherent box mode with random phase and narrow radius also fails the isotropic Gaussian radial test even if its spectrum agrees.
* Conversely a skew linear rotation between equal-precision coordinates preserves the Gaussian exactly but produces time-antisymmetric lag correlations. Equal-time spectra and amplitudes can be Gibbs while conditional transfers, response or path asymmetry still require a driven description. A quadratic covariance test and a histogram test do not identify probability currents.

The result is a criterion in terms of forcing, damping and conditional transfer. A prediction from nominal forcing amplitude and scale ratio alone would require a dynamical estimate of the eliminated triads.
