# PC-010791 · Loss and noise tolerance of full-basis one-sided quantum key distribution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

**Problem:** `PC-010791` (`PC-10791`) · **Status:** Full solution (all prime powers $d \ge 2$)

## Summary of Resolution

We completely resolve **PC-010791** for all prime powers $d = p^r \ge 2$ under the exact honest depolarizing-loss model ($\rho_{\mathrm{iso}}(\nu) = \nu|\Phi_d^+\rangle\langle\Phi_d^+| + (1-\nu)\mathbb{I}_{d^2}/d^2$, Alice's detection efficiency $\eta \in [0, 1]$ with no-click recorded as an additional outcome $\perp$, calibrated Bob supplying the raw key for one-way reverse reconciliation on matching MUB settings, and untrusted Alice, source, and channel):

1. **Exact Two-Basis Rate (Theorem 1):** For every prime power $d \ge 2$ and every $(\nu, \eta) \in [0, 1]^2$,
   $$r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta) = \max\Big\{0,\; (2\eta - 1)\log_2 d - 2\eta\,h_d(\nu)\Big\}, \qquad \mathcal{R}_{\mathrm{2\text{-}basis}}(d) = \left\{(\nu, \eta) \in (0,1]^2 : \eta > \frac{\log_2 d}{2(\log_2 d - h_d(\nu))}\right\},$$
   proved tight by the entropic uncertainty relation (lower bound) and an explicit 3-component Bell-diagonal + purified-assemblage/erasure attack (upper bound).
2. **Exact Collapse of Single-Key-Basis Full-$(d+1)$-MUB Protocol Ib (Theorem 2 — Answer: NO):** Even when all $d+1$ complete finite-field stabilizer MUBs are measured and the full joint correlation table $p(a,b|x,y)$ (hence the complete steering assemblage) is constrained, designating a single key basis gives **zero** advantage over the two-basis protocol:
   $$r_\infty^{\mathrm{single}}(\nu, \eta) = r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta), \qquad \mathcal{R}_{\mathrm{single}}(d) = \mathcal{R}_{\mathrm{2\text{-}basis}}(d) \qquad \forall d = p^r \ge 2,\ \forall (\nu,\eta) \in [0,1]^2.$$
   This is proved via an explicit rank-$d$ phase-dephasing attack $\rho_{AB}^{(0)}(\nu)$ paired with classically depolarized key measurement on Alice's untrusted box and an erasure mixture, which also explains why the lossless $d=3$ von Neumann single-key-basis curve in `arXiv:2608.25915` (Appendix B.2, Fig. 5) cannot surpass $q_{\mathrm{cr}} = 0.23919$ ($\nu_{\mathrm{cr}} = 0.76081$).
3. **Universal Upper Bound & Noiseless / $\eta \le 1/2$ Collapse (Theorem 3):** Purifying the honest erasure-depolarized state yields
   $$r_\infty^{\mathrm{all}}(\nu, \eta) \le r_{\mathrm{hon}}(\nu, \eta) = \max\Big\{0,\; (2\eta - 1)\log_2 d - \eta\,H_{\mathrm{iso}}(\nu)\Big\}$$
   for all prime powers $d \ge 2$ and all $(\nu, \eta) \in [0, 1]^2$. In particular, $r_\infty^{\mathrm{all}}(\nu, \eta) = 0$ for all $\eta \le 1/2$ (disproving the conjecture in `arXiv:2607.08709` that multi-key-basis one-way reverse reconciliation with extra outcome $\perp$ could achieve positive key below $\eta = 1/2$), and at $\nu = 1$ all three protocols coincide with rate $\max\{0, (2\eta - 1)\log_2 d\}$.
4. **Strict Simultaneous Noise-and-Loss Separation for All-Matching-Bases Protocol Ic (Theorem 4 — Answer: YES):** Using the Brown–Fawzi–Fawzi (BFF) integral representation inside the joint Level-1 NPA-MP relaxation, exact Clifford twirling ($G_d = \mathrm{SL}(2,\mathbb{F}_d)\ltimes\mathbb{F}_d^2$), exact unitary block-diagonalization, $Z$-subgroup dephasing, Schur-complement convexity reduction via the permutation twirl $T_c(p,q)=(cp,q)$, and exact analytic elimination, we obtain a closed-form elementary integral lower bound $H_{\mathrm{L1\text{-}BFF}}(d, \nu, \eta)$ (and a completely parameter-free bound $H_{\mathrm{elem}}(d, \nu, \eta)$) proving rigorously for **every prime power $d \ge 2$**:
   $$\mathcal{R}_{\mathrm{2\text{-}basis}}(d) = \mathcal{R}_{\mathrm{single}}(d) \subsetneq \mathcal{R}_{\mathrm{all}}(d) \subseteq \mathcal{R}_{\mathrm{hon}}(d).$$
   We prove strict separation analytically for all $d \ge 81$ at $\eta = 0.90$ via a 3-step elementary proof ($r_\infty^{\mathrm{all}}(\nu_2(d,0.90), 0.90) \ge +0.12005 > 0$), verify all 31 prime powers $2 \le d < 81$, construct explicit unreduced dual sum-of-squares (SOS) certificates with zero symmetry assumptions at $d=2$ and $d=3$, and show that the certified bound converges to $100\%$ of the device-dependent upper bound $r_{\mathrm{hon}}$ as $d \to \infty$ (capturing $86.2\%$ at $d=2$, $93.8\%$ at $d=3$, $98.5\%$ at $d=7$, $99.2\%$ at $d=11$, and $99.9999\%$ at $d = 10^6$).

## Files

- [proof.md](proof.md) — Complete self-contained mathematical proof, explicit attacks, Clifford-reduced closed-form BFF lower bound, unreduced dual SOS certificates, and tight threshold comparison tables.
- [verify_all.py](verify_all.py) — Deterministic, self-contained verification script covering all 10 verification modules (symbolic identities, explicit prime-power MUBs, explicit attacks, unreduced dual SOS certificates, all-prime-powers certification, and negative controls).
- [verification_output.txt](verification_output.txt) — Verbatim output of `verify_all.py`.
- [log.md](log.md) — Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all files in this directory.

## Sources

- M. Mothsara, S. Goel, B. Ghosh, V. Srivastav, W. McCutcheon, M. Malik, and G. Murta, *Robust One-Sided Device-Independent Quantum Key Distribution via High-Dimensional Steering*, `https://arxiv.org/abs/2607.08709` (2026).
- A. Bluhm, G. Koßmann, M. Sandfuchs, R. Schwonnek, G. Viola, and R. Wolf, *Computing key rates for one-sided device-independent quantum key distribution*, `https://arxiv.org/abs/2608.25915` (2026).

Text and data are released under CC BY 4.0; code under Apache-2.0.
