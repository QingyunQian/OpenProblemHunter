# Two-Way Quantum Capacity of a Bosonic Thermal Amplifier (`op_709c2048154de463`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_709c2048154de463`**: determining the exact unconstrained two-way-assisted quantum capacity $Q_2(\mathcal{A}_{\kappa, b})$ of the single-mode phase-insensitive bosonic thermal amplifier $\mathcal{A}_{\kappa, b}$ for every power gain $\kappa > 1$ and bath mean photon number $b \ge 0$.

## Problem Summary

For power gain $\kappa > 1$ and thermal bath occupation $b \ge 0$, the single-mode bosonic thermal amplifier $\mathcal{A}_{\kappa, b}$ is realized by a two-mode squeezer coupling input mode $a$ to a fresh independent thermal environment mode $e$ in state $\tau_b$ ($[a, a^\dagger] = [e, e^\dagger] = 1$), with output annihilation operator
$$a_{\mathrm{out}} = \sqrt{\kappa}\,a + \sqrt{\kappa - 1}\,e^\dagger$$
and the complementary output mode discarded. Allowed protocols use arbitrary adaptive local quantum operations and unlimited two-way authenticated public classical communication (LOCC) between channel uses, with no initial shared entanglement or secret key; the unconstrained capacity $Q_2(\mathcal{A}_{\kappa, b})$ is the supremum of asymptotically achievable qubit transmission (equivalently, ebit distribution) rates over all finite mean input-photon budgets $N < \infty$.

- **Open question:** Determine the exact value (closed-form or single-letter computable characterization) of $Q_2(\mathcal{A}_{\kappa, b})$ throughout the noisy non-entanglement-breaking region $\kappa > 1$, $0 < b < \frac{1}{\kappa - 1}$.
- **Best known results & benchmarks:**
  - *Exact boundaries:* At $b = 0$ (quantum-limited amplifier), $Q_2(\mathcal{A}_{\kappa, 0}) = \log_2\!\frac{\kappa}{\kappa - 1}$ (`PLOB17` Eq. (28)). For $b \ge \frac{1}{\kappa - 1}$, $\mathcal{A}_{\kappa, b}$ is entanglement breaking (`Holevo08`), so $Q_2(\mathcal{A}_{\kappa, b}) = 0$.
  - *Positivity and strict improvement over coherent information (`MLG25`, Nature Photonics **19**, 329–334, 2025, Supplemental Theorems S21–S22):* $Q_2(\mathcal{A}_{\kappa, b}) > 0$ holds throughout $0 \le b < \frac{1}{\kappa - 1}$ (even at every finite input-energy budget $N > 0$). Moreover, an explicit Fock-truncation, P1/P2 recurrence, and improved hashing protocol achieves strictly positive rates across the entire interval $\kappa \in \big[\frac{1}{1 - 2^{-g_2(b)}},\, 1 + \frac{1}{b}\big)$ where the coherent-information lower bound $\max\!\big\{0, \log_2\frac{\kappa}{\kappa - 1} - g_2(b)\big\}$ vanishes—proving coherent information is not exact.
  - *Exact PLOB / PPT-assisted upper bound (`PLOB17` Eq. (26); Barber–Pirandola `arXiv:2610.26783v2`, Theorem 2):* $Q_2(\mathcal{A}_{\kappa, b}) \le Q_{\mathrm{PPT}}(\mathcal{A}_{\kappa, b}) = \log_2\!\frac{\kappa^{b+1}}{\kappa - 1} - g_2(b)$ for $0 \le b < \frac{1}{\kappa - 1}$.
  - *Exact reciprocity & reduction to TMSV state distillation (Pirandola `arXiv:2612.25094v1`, Eq. (20); Pirandola–Barber–Banchi–Spedalieri `arXiv:2612.27191v1`, Corollaries 5–6):* $Q_2(\mathcal{A}_{\kappa, b}) = Q_2(\mathcal{L}_{1/\kappa, b}) = \lim_{N \to \infty} E_D\!\big((\mathrm{id}\otimes \mathcal{A}_{\kappa, b})(|\psi_N\rangle\langle\psi_N|)\big)$, where $|\psi_N\rangle$ is the two-mode squeezed vacuum of mean photon number $N$. The exact value of this infinite-energy two-way LOCC distillation limit remains open for every $0 < b < \frac{1}{\kappa - 1}$.

## Files

- `verify.py`: Pure Python 3 standard library deterministic benchmark and calibration suite (`0.5716 s` runtime) plus `--check-json` candidate validator.
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic benchmark and calibration suite:
```bash
python3 -B verify.py
```

Validate proposed numerical evaluations of $Q_2(\mathcal{A}_{\kappa, b})$ against all known rigorous lower/upper bounds and monotonicity constraints:
```bash
python3 -B verify.py --check-json candidate.json
```
