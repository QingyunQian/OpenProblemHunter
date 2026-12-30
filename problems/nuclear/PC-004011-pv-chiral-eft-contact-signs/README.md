# PC-004011 · Origin of Opposite $I=0$ and $I=2$ Contact Signs and Unsuppressed $|h_\rho^2 / h_\rho^0|$ in Parity-Violating Chiral EFT

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004011/) · [Proof & analysis](proof.md) · [Verification script](verify_all.py) · [Verification output](verification_output.txt) · [Research log](log.md) · [Redacted initial trajectory](trace/session_trajectory_redacted.jsonl) · [Redacted revision-1 trajectory](trace/revision_1_trajectory_redacted.jsonl)

## Summary

We resolve both open questions of **PC-004011** in the exact $I = 0 \oplus 2$ four-quark operator basis, $\overline{\mathrm{MS}}$-HV (and $\overline{\mathrm{MS}}$-NDR) renormalization prescriptions, and $\mu = 2\,\text{GeV}$ matching scale of Gardner et al. (2026) (`arXiv:2605.07826`) and Muralidhara & Gardner (`arXiv:2203.00033`, `arXiv:2210.03567`, `arXiv:2311.05086`):

1. **Operator mixing *reduces* $|h_\rho^2 / h_\rho^0|$ (refuting the mixing-enhancement conjecture)**:
   - At the weak scale $\mu = M_W$ (zero QCD running), $|h_\rho^2 / h_\rho^0|$ is already $> 1$: $1.3230$ in Wigner–Eckart-exact Direct + Fierz factorization (and $0.8269$ at $N_c \to \infty$; $1.6648$ in the published `arXiv:2210.03567` Eq. (25) expression). The naive $\sin^2\theta_W \approx 0.23$ estimate is amplified by $5.73\times$ at tree level via the electroweak $Z/W$ ratio ($0.5064$), DDH isospin CG factor ($2\sqrt{6}/3 = 1.6330$), and color-Fierz ratio ($8/5 = 1.6000$).
   - Diagonal RG running leaves $|h_\rho^2 / h_\rho^0|$ identically invariant ($0.00\%$ shift at both LO and NLO).
   - Off-diagonal current–current color mixing suppresses the purely symmetric-color $h_\rho^2$ ($\gamma_+^{(0)} = +4$) while enhancing the $60\%$ antisymmetric-color $h_\rho^0$ ($\gamma_-^{(0)} = -8$), reducing $|h_\rho^2 / h_\rho^0|$ monotonically as $\mu$ runs downward: at $\mu = 2\,\text{GeV}$, full consistent NLO running lowers it to $0.8874$ in $\overline{\mathrm{MS}}$-HV ($-32.9\%$ from tree; $0.9429$ in `GM-pub`) and $0.9488$ in $\overline{\mathrm{MS}}$-NDR ($-28.3\%$; $1.0377$ in `GM-pub`).
2. **Physically consistent $\gamma_5^{\mathrm{DDH}}$ matching and stability of the opposite-sign contact pattern ($C_0 < 0, C_1 < 0, C_3 > 0$)**:
   - Exact $4\times 4$ Dirac two-nucleon Born matching (`res = 1.12e-13`) and VMD positivity ($\sqrt{2}f_\rho g_\rho/m_\rho = +1.0724 > 0$) prove that the DDH/ChEFT potential Eq. (17) of `arXiv:2605.07826` requires $\gamma_5^{\mathrm{DDH}} = -\gamma_5^{\mathrm{BD}}$, flipping all factorized vector couplings ($h_V^{(\mathrm{DDH})} = -h_V^{(\mathrm{BD})}$) and giving consistent pure-factorization contact signs **$(C_0 < 0, C_1 < 0, C_3 > 0)$** (`(-3.945, -1.312, +1.007) x 10^-6`; the unflipped `(+3.94, +1.31, -1.01)` in `2605.07826` Table 2 is its exact negation). The relative opposite sign between $I=0$ and $I=2$ ($C_0 C_3 < 0, C_1 C_3 < 0$) is strictly $\gamma_5$-invariant and arises from $1 - 2\sin^2\theta_W < \cos^2\theta_c$ combined with $\kappa_V = 3.70 > 1$.
   - **Deterministic 1024-corner 10D box**: $C_0 < 0$ ($\max C_0 = -0.7076$) and $C_3 > 0$ ($\min C_3 = +0.1688$) hold deterministically over all 1024 corners; $C_1 < 0$ holds deterministically on the **equal-cutoff sub-box** ($\Lambda_\rho = \Lambda_\omega \in [1.2, 3.0]\,\text{GeV}$, $\max C_1 = -0.0641 < 0$), but crosses zero ($\max C_1 = +0.1597$) at the extreme decoupled-cutoff corner ($\Lambda_\rho = 1.2, \Lambda_\omega = 3.0\,\text{GeV}$).
   - **Monte Carlo sampled fractions ($10^6$ draws per ensemble under stated priors, not deterministic bounds)**: Sampled retention of $(C_0 < 0, C_1 < 0, C_3 > 0)$ is **$100.00\%$** in perturbative/LQCD/factorization ensembles (`L1`, `L2`, `L2g`), **$98.72\%$** under $\mathcal{O}(1/N_c) \approx 30\%$ non-factorizable uncertainties (`L3A`), **$90.49\%$** under $50\%$ non-factorizable uncertainties (`L3C`), and **$72.05\%$** under DDH-scale $\mathcal{O}(100\%)$ isoscalar non-factorizable uncertainties (`L3B`: $f(C_3 > 0) = 100.00\% > f(C_0 < 0) = 80.39\% > f(C_1 < 0) = 77.52\%$), identifying $C_1$ as the most fragile contact ($h_\omega^0 / h_\rho^0 < +1.023$). Consistent $\gamma_5^{\mathrm{DDH}}$ pure factorization yields $h_{\rho-\omega} \approx +9.9\text{ to }+11.9 \times 10^{-7}$ (opposite to experiment $-17.0 \pm 6.6$), explaining why large negative non-factorizable $I=0$ terms (as in DDH 1980) are physically required.

## Reproduction

Run with Python 3, NumPy, and SciPy:

```bash
python3 -B verify_all.py
```

All assertions and numerical outputs match [verification_output.txt](verification_output.txt) with deterministic per-ensemble seeds (`40112026..40112031`).

## License

Text and data are licensed under CC BY 4.0; code (`verify_all.py`) is licensed under Apache-2.0.
