# PC-004011 · Origin of Opposite $I=0$ and $I=2$ Contact Signs and Unsuppressed $|h_\rho^2 / h_\rho^0|$ in Parity-Violating Chiral EFT

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004011/) · [Proof & analysis](proof.md) · [Verification script](verify_all.py) · [Verification output](verification_output.txt) · [Research log](log.md) · [Redacted AI trajectory](trace/session_trajectory_redacted.jsonl)

## Summary

We resolve both open questions of **PC-004011** in the exact $I = 0 \oplus 2$ four-quark operator basis, $\overline{\mathrm{MS}}$-HV (and $\overline{\mathrm{MS}}$-NDR) renormalization prescriptions, and $\mu = 2\,\text{GeV}$ matching scale of Gardner et al. (2026) (`arXiv:2605.07826`) and Muralidhara & Gardner (`arXiv:2203.00033`, `arXiv:2210.03567`, `arXiv:2311.05086`):

1. **Operator mixing *reduces* $|h_\rho^2 / h_\rho^0|$ (refuting the mixing-enhancement conjecture)**:
   - At the weak scale $\mu = M_W$ (zero QCD running), $|h_\rho^2 / h_\rho^0|$ is already $> 1$: $1.3230$ in Wigner–Eckart-exact Direct + Fierz factorization (and $0.8269$ at $N_c \to \infty$; $1.6648$ in the published `arXiv:2210.03567` Eq. (25) expression). The naive $\sin^2\theta_W \approx 0.23$ estimate is amplified by $5.73\times$ at tree level via the electroweak $Z/W$ ratio ($0.5064$), DDH isospin CG factor ($2\sqrt{6}/3 = 1.6330$), and color-Fierz ratio ($8/5 = 1.6000$).
   - Diagonal RG running leaves $|h_\rho^2 / h_\rho^0|$ identically invariant ($0.00\%$ shift at both LO and NLO).
   - Off-diagonal current–current color mixing suppresses the purely symmetric-color $h_\rho^2$ ($\gamma_+^{(0)} = +4$) while enhancing the $60\%$ antisymmetric-color $h_\rho^0$ ($\gamma_-^{(0)} = -8$), reducing $|h_\rho^2 / h_\rho^0|$ monotonically as $\mu$ runs downward: at $\mu = 2\,\text{GeV}$, full consistent NLO running lowers it to $0.8874$ in $\overline{\mathrm{MS}}$-HV ($-32.9\%$ from tree; $0.9429$ in `GM-pub`) and $0.9488$ in $\overline{\mathrm{MS}}$-NDR ($-28.3\%$; $1.0377$ in `GM-pub`).
2. **Stability of the contact sign pattern ($C_0 > 0, C_1 > 0, C_3 < 0$)**:
   - The opposite sign between $I=0$ and $I=2$ arises structurally from $1 - 2\sin^2\theta_W < \cos^2\theta_c$ in the Standard Model weak Hamiltonian (giving $h_\rho^2 / h_\rho^0 < 0$ in pure factorization) combined with $\kappa_V = 3.70 > 1$ in resonance saturation.
   - Across $10^6$-draw correlated Monte Carlo ensembles and a 1024-corner 10D convex box check, $(C_0 > 0, C_1 > 0, C_3 < 0)$ is **$100.00\%$ stable** against LQCD, scale, scheme, color-Fierz ($\xi_c \in [0, 2/3]$), strong-coupling (DDH, CD-Bonn, Bonn-B), cutoff, and axial-vector $a_1(1260)$ uncertainties, and **$98.72\%$ stable** under $\mathcal{O}(1/N_c) \approx 30\%$ non-factorizable matrix-element uncertainties.
   - Under DDH-scale ($\mathcal{O}(100\%)$) non-factorizable $I=0$ uncertainties (with Pati–Woo protecting $I=2$), joint stability drops to **$72.03\%$** ($P(C_3 < 0) = 100.00\% > P(C_0 > 0) = 80.30\% > P(C_1 > 0) = 77.55\%$), identifying $C_1$ as the most fragile contact ($h_\omega^0 / |h_\rho^0| > -1.023$ boundary). An exact $4\times 4$ Dirac $\gamma_5^{\mathrm{BD}} = -\gamma_5^{\mathrm{DDH}}$ audit further reconciles Gardner et al. (2026) with DDH (1980).

## Reproduction

Run with Python 3, NumPy, and SciPy:

```bash
python3 -B verify_all.py
```

All assertions and numerical outputs match [verification_output.txt](verification_output.txt) with deterministic per-ensemble seeds (`40112026..40112031`).

## License

Text and data are licensed under CC BY 4.0; code (`verify_all.py`) is licensed under Apache-2.0.
