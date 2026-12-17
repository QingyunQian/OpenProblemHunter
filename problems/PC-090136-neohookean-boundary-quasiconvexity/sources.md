# Verified Sources Used (PC-90136)

Every source listed below was directly downloaded, opened, and inspected during this investigation.

1. **Physics Commons Problem PC-90136 (GitHub Issue #1698)**  
   *Sharp loss of boundary quasiconvexity for a compressed incompressible neo-Hookean half-plane*, proposed by Xinglang Zhang and Zhiqing Cui (16 December 2026).  
   URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/1698  
   Inspected: Full issue body, problem statement, scale-free Rayleigh-quotient formulation, open benchmarks, and maintainer acceptance comments.

2. **Proposer Pinned Calibration Materials (`DelicateNorman/pc-open-questions-20261216`, commit `aecc98c7a198d32ae9295ce0a0db89fa6c24df94`)**  
   URL: https://github.com/DelicateNorman/pc-open-questions-20261216/tree/aecc98c7a198d32ae9295ce0a0db89fa6c24df94/crease  
   Files inspected: `README.md`, `verify.py`, and `trace.jsonl`.  
   Used for: Exact problem conventions, scale-free energy identity $\frac{2\lambda^2}{\mu}\Delta_\lambda = \lambda^4 A - B$, Biot lower benchmark $\sqrt{s} \approx 0.543689$ ($s^3+s^2+3s-1=0$), and qualitative upper bound argument via geometric rigidity.

3. **C. Lonati and D. Riccobelli (2026)**  
   *Loss of quasiconvexity at the boundary and crease nucleation in nonlinear elastic media*, arXiv:2612.24194v1 (15 December 2026).  
   URL: https://arxiv.org/pdf/2612.24194v1  
   Inspected: Sections 1–5 (Theorem 2.1, Remarks 1–6, Table 1, Figures 1–3) and Appendices A–B (global injectivity proof in mixed polar coordinates $(t, \vartheta)$ and smooth regularization at the crease tip and interfaces).  
   Used for: Baseline crease geometry, uncertified numerical benchmarks ($\lambda = 0.640$ negative, $\lambda = 0.641$ positive; $\lambda = 0.666$ non-injective with overlap), and the mixed-coordinate framework generalized here to multi-harmonic profiles with uncoupled reference stretch $\lambda_0$.

4. **S. Conti (2026)**  
   *Lecture notes on geometric rigidity and Korn's inequality in elasticity*, arXiv:2612.14730v1 (December 2026).  
   URL: https://arxiv.org/pdf/2612.14730v1  
   Inspected: Sections 1–4, including Theorem 2.1 (Korn's inequality) and Theorem 3.1 (Friesecke–James–Müller geometric rigidity estimate).  
   Used for: Context on why the proposer's qualitative upper bound $\lambda_c < 1$ via geometric rigidity carried no explicit constant, motivating our self-contained 2D holomorphic-rigidity proof yielding the first explicit quantitative upper bound.
