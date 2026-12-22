# PC-3088 · Conditional current-string criteria for diffusive width and Gaussian scaling

Compute positive thermodynamic current Lanczos hoppings $b_n$ from local commutators, with $m_0=1$, $m_n=\prod_{r=1}^n(b_{2r-1}/b_{2r})^2$ and $x_n=\sum_{r<n}1/(m_r b_{2r+1}^2)$. If $x_n\to\infty$ and $\sum_{x_n\le x}m_n\sim\rho x$ with $0<\rho<\infty$, the ordinary-time normalized second moment is $2Dt+o(t)$, with $D=K/(\chi\sqrt{\rho})$ for current weight $K$ and susceptibility $\chi$. This allows oscillations in individual ratios. A separate sufficient condition on the finite-momentum projected recursion yields Gaussian hydrodynamic scaling. We derive the implication via a variational limit and spectral rescaling without assuming a convergent Green–Kubo integral or monotonicity. The calculation of finite commutators is illustrative. Neither infinite-tail test is established in a perturbed nonintegrable chain.

Conditional transport implication. The large-order hypothesis at fixed perturbation, and its joint small-momentum version for Gaussian scaling, remain unproved for the target physical regime.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3088) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Read [the derivation](proof.md) for the theorem. Run `python3 -B moments.py` for [six exact recursion steps](moments.txt) and `python3 -B verify.py` for independent matrix and tridiagonal checks. Use Python 3.12 and NumPy 2.4. The finite examples illustrate the input data required by the criterion. They cannot settle its asymptotic hypothesis for a particular chain.

Text and data under CC BY 4.0. Code under Apache-2.0.

### Additional sources for the revision

[Kasahara](https://doi.org/10.4099/math1924.1.67) · [Lunt et al.](https://arxiv.org/pdf/2504.18311v3) · [Linz et al.](https://arxiv.org/pdf/2502.18095v1)
