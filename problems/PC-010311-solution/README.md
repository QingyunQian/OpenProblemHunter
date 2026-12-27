# PC-10311 · Stationary Neumann vortices concentrating on any prescribed nondegenerate orthogonal chord

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010311/) · **full solution**

Yes. For all sufficiently small core sizes there are stationary homogeneous Neumann solutions whose normalized energy measures converge on the closure to arclength on the chosen segment. A relative-current isolation argument controls the stress error by the length deficit of one arc, including all possible boundary concentration. Four-dimensional Jacobian compactness gives the needed time-slice comparison along selected heat flows.

This proves spatial concentration, including for positive Morse index. It uses the same-boundary-component hypothesis for a continuous family of exterior closures. It requires no convexity of the domain and no assertion that the unrestricted straight line meets the domain only in the given segment.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Jerrard and Sternberg, Critical points via Γ-convergence](https://ems.press/content/serial-article-files/31675), in particular Section 6 on critical values and the linking framework.
- [Colinet, Jerrard and Sternberg, arXiv:2101.03575](https://arxiv.org/abs/2101.03575), closed geodesic theorem and heat-flow selection strategy.
- [Jerrard and Soner, The Jacobian and the Ginzburg–Landau energy, Theorem 5.2](https://soner.princeton.edu/sites/g/files/toruqf4216/files/soner/files/48-soner-calcvar-02.pdf), compactness and local lower bound.
- [Bonicatto, Del Nin and Pasqualetto, arXiv:2104.07593, Theorem 5.3](https://arxiv.org/abs/2104.07593), additive decomposition of integral 1-currents.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
