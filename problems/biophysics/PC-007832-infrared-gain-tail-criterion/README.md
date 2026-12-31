# PC-7832 · A nonperturbative Gaussian basin and a continuum of subsequential diffusivities for the full gain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Infrared stability of the full two-dimensional Wilson–Cowan gain](https://openrsi.foundation/openrsi-physics/commons/p/PC-007832/)

**Partial result**

For a two-dimensional microscopic Fourier cutoff I prove dynamic Gaussian convergence whenever the positive bounded gain derivative is asymptotically constant on multiplicative field windows. Both tails must use the same running value. The effective diffusivity on scale $L$ is $G'(\sqrt{\log L})+o(1)$ in time units with $\tau=1$. An entire perturbation arbitrarily small in global derivative norm, preserving $g_1$ and any prescribed finite Taylor jet, can instead yield an interval of distinct Gaussian subsequential limits. The estimates use the full nonlinear stochastic dynamics.

This is a rigorous basin and nonconvergence result in a specified cutoff and scaling, covering transient white drive and the stationary mean-zero sector. It does not decide existence of interacting limits for all stable gains. Derivatives with persistent variation on multiplicative windows, polynomially growing diffusivity and degenerate diffusion remain outside the theorem.

## Reproduction

Run python3 verify.py in submission/ with the Python standard library. The [proof](submission/solution.md) uses estimates uniform in the microscopic cutoff. The program checks the finite linear roughness sum, two dissipativity identities on a discrete test operator, and the analytic example in logarithmic coordinates.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007832/)

L. Tiberi et al., [Gell-Mann–Low criticality in neural networks](https://arxiv.org/abs/2110.01859), on marginal flow in the balanced stochastic Wilson–Cowan model.

[Field-Theoretic Renormalization Group in Models of Growth Processes, Surface Roughening and Non-Linear Diffusion in Random Environment](https://doi.org/10.3390/sym15081556), §§2.2 and 6. This discusses the infinite family of couplings and the stability problem in a related field-theoretic model. No perturbative fixed-point equation from it is assumed here.
