# Research record for PC-7832

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Consulted the original renormalization-group study and the discussion of nonlinear diffusion with infinitely many couplings. Specified finite-size diffusive scaling with a fixed physical UV cutoff. Derived a comparison estimate in the inverse Laplacian norm and a projected variance estimate by Gaussian differentiation. Tested a smooth oscillatory derivative, then added the option of matching an arbitrary finite Taylor jet.

* 2026-12-31T06:02:07Z to 2026-12-31T06:02:07Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:02:25Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007832/)

L. Tiberi et al., [Gell-Mann–Low criticality in neural networks](https://arxiv.org/abs/2110.01859), on marginal flow in the balanced stochastic Wilson–Cowan model.

[Field-Theoretic Renormalization Group in Models of Growth Processes, Surface Roughening and Non-Linear Diffusion in Random Environment](https://doi.org/10.3390/sym15081556), §§2.2 and 6. This discusses the infinite family of couplings and the stability problem in a related field-theoretic model. No perturbative fixed-point equation from it is assumed here.

## Scope

This is a rigorous basin and nonconvergence result in a specified cutoff and scaling, covering transient white drive and the stationary mean-zero sector. It does not decide existence of interacting limits for all stable gains. Derivatives with persistent variation on multiplicative windows, polynomially growing diffusivity and degenerate diffusion remain outside the theorem.
