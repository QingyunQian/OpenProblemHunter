# Secret-Key Capacity of Bosonic Thermal Attenuators and Amplifiers (`op_2e91f2de9c41103f`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_2e91f2de9c41103f`**: determining the exact unconstrained two-way secret-key capacity $K(\mathcal{L}_{\eta, b}) = K(\mathcal{A}_{1/\eta, b})$ of single-mode bosonic thermal attenuators and thermal amplifiers across the noisy non-entanglement-breaking regime.

## Problem Summary

Fix transmissivity $0 < \eta < 1$ (equivalently reciprocal power gain $\kappa = 1/\eta > 1$) and thermal bath mean photon number $b \ge 0$. The single-mode thermal attenuator $\mathcal{L}_{\eta, b}$ and thermal amplifier $\mathcal{A}_{\kappa, b}$ are governed by the Heisenberg relations $a_{\mathrm{out}} = \sqrt{\eta}\,a + \sqrt{1 - \eta}\,e$ and $a_{\mathrm{out}} = \sqrt{\kappa}\,a + \sqrt{\kappa - 1}\,e^\dagger$, respectively, where $e$ is a fresh thermal mode $\tau_b$ of mean photon number $b$ at each independent use. Alice and Bob share no initial entanglement or secret key and interleave channel uses with arbitrary adaptive local quantum operations and unlimited authenticated two-way public classical communication, without a fixed input-energy cap (supremum over finite mean input photon budgets).

- **Open question:** What is the exact unconstrained secret-key capacity $K(\mathcal{L}_{\eta, b})$—equivalently $K(\mathcal{A}_{\kappa, b}) = K(\mathcal{L}_{1/\kappa, b})$ via mutual reverse-direction Braunstein–Kimble teleportation simulation—for every $0 < \eta < 1$ and $0 < b < \frac{\eta}{1 - \eta}$ (equivalently $\kappa > 1$ and $0 < b < \frac{1}{\kappa - 1}$)?
- **Best known results (as of December 2026):**
  - *Exact boundaries:* At $b = 0$, $K(\mathcal{L}_{\eta, 0}) = -\log_2(1 - \eta)$ and $K(\mathcal{A}_{\kappa, 0}) = \log_2\!\frac{\kappa}{\kappa - 1}$ (`PLOB17`; finite-energy exact closure in `arXiv:2610.06832v3` and `arXiv:2612.27191v1`). At $b \ge \frac{\eta}{1 - \eta}$, the channel is entanglement breaking and $K = 0$ (Holevo 2008).
  - *Positivity region and non-Gaussian lower bounds:* Mele, Lami, and Giovannetti (`Nature Photonics` **19**, 329–334, 2025; `arXiv:2303.12867v4`) proved $K(\mathcal{L}_{\eta, b}) > 0$ iff $b < \frac{\eta}{1 - \eta}$ and gave Fock-projection recurrence-and-hashing lower bounds strictly positive where the optimal fully Gaussian single-mode measurement bound (Ortolano–Pirandola–Banchi, `arXiv:2512.15502v1`, coinciding with reverse/forward coherent information) vanishes. Barber and Pirandola (`arXiv:2609.27792v2`; `doi:10.5281/zenodo.25343768`, December 17, 2026) further proved strict separation above reverse coherent information throughout the entire noisy non-EB region.
  - *State-distillation reduction:* Pirandola, Barber, Banchi, and Spedalieri (`arXiv:2612.27191v1`, December 16, 2026) reduced both finite-energy and unconstrained secret-key capacities to non-adaptive private-key distillation of the TMSV probe output: $K_2(\mathcal{L}_{\eta, b}, N) = K_D(\omega_N)$ and $K(\mathcal{L}_{\eta, b}) = \lim_{N \to \infty} K_D(\omega_N)$, leaving the exact value open for every $0 < b < \frac{\eta}{1 - \eta}$.

## Files

- `verify.py`: Pure Python 3 standard library calibration suite (TMSV symplectic EB boundary, exact mutual Braunstein–Kimble simulation and trace-distance decay, quantum-limited closure, Gaussian RCI vs. `MLG25` non-Gaussian lower bounds vs. PLOB converse, and `--check-json` checker).
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Physics Commons `[New problem]` issue title and exact 12-heading submission body.

## Usage

Run the deterministic calibration suite:
```bash
python3 -B verify.py
```

Check proposed capacity values in a JSON file (list or object with `eta` or `kappa`, `b`, and `K`):
```bash
python3 -B verify.py --check-json candidate.json
```
