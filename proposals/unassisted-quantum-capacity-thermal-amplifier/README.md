# Unassisted Quantum Capacity of a Bosonic Thermal Amplifier (`op_9966229e2ac69eee`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_9966229e2ac69eee`**: determining the exact unconstrained unassisted quantum capacity $Q(\mathcal{A}_{\kappa, b})$ of the single-mode phase-insensitive bosonic thermal amplifier across all gain and thermal noise parameters.

## Problem Summary

For power gain $\kappa > 1$ and thermal bath mean photon number $b \ge 0$, the memoryless single-mode thermal amplifier $\mathcal{A}_{\kappa, b}$ acts on canonical annihilation operators ($[a, a^\dagger] = [e, e^\dagger] = 1$) via two-mode squeezing
$$a_{\mathrm{out}} = \sqrt{\kappa}\,a + \sqrt{\kappa - 1}\,e^\dagger$$
with a fresh independent thermal bath state $\tau_b$ of mean photon number $b$ at each use and the complementary output discarded. Let $Q(\mathcal{A}_{\kappa, b}, N)$ be the unassisted quantum capacity (in qubits per channel use) under an average input photon budget $\le N$ per use, with arbitrary entangled multi-use encodings, joint decoding, and no classical communication or pre-shared entanglement assistance; define the unconstrained capacity $Q(\mathcal{A}_{\kappa, b}) := \sup_{N < \infty} Q(\mathcal{A}_{\kappa, b}, N)$.

- **Open question:** Determine the exact value of $Q(\mathcal{A}_{\kappa, b})$ for every $\kappa > 1$ and $b > 0$ across the unresolved non-antidegradable noisy regime outside the explicit low-noise region—in particular throughout
  $$\kappa_{\mathrm{SL}}^{\mathrm{Pir}}(b) < \kappa < \kappa_{\mathrm{AD}}(b) := 1 + \frac{1}{2b},$$
  spanning both the intermediate regime $\kappa_{\mathrm{SL}}^{\mathrm{Pir}}(b) < \kappa < \kappa_{\mathrm{th}}(b)$ (where thermal coherent information is positive yet its optimality is unproved) and the non-Gaussian super-threshold band $\kappa_{\mathrm{th}}(b) \le \kappa < \kappa_{\mathrm{AD}}(b)$ (where all multimode Gaussian inputs give zero rate yet $Q(\mathcal{A}_{\kappa, b}) > 0$).
- **Best known results (through December 2026):**
  - *Exact boundaries:* $Q(\mathcal{A}_{\kappa, 0}) = \log_2\!\frac{\kappa}{\kappa - 1}$ (`PLOB17`), and $Q(\mathcal{A}_{\kappa, b}) = 0$ for all $2b(\kappa - 1) \ge 1$ where $\mathcal{A}_{\kappa, b}$ is antidegradable (`WPGG07`).
  - *Exact positivity & absence of Gaussian superadditivity (Mele–Catalano–Fanizza–Giovannetti–Lami, Dec 2026 preprint `arXiv:2607.27449v4`, Theorems 3 & 4, SM Sec. IV):* $Q(\mathcal{A}_{\kappa, b}) > 0 \iff 2b(\kappa - 1) < 1$, and for every $m \ge 1$ the $m$-use Gaussian coherent information equals the single-use thermal value $\max\{0, \log_2\!\frac{\kappa}{\kappa - 1} - g_2(b)\}$ (vanishing for $\kappa \ge \kappa_{\mathrm{th}}(b) := (1 - 2^{-g_2(b)})^{-1}$), whereas finite-energy single-mode non-Gaussian Fock-comb states achieve strictly positive coherent information beyond $\kappa_{\mathrm{th}}(b)$ (e.g., certified $[1.91, 1.92] \times 10^{-7}$ at $b = 2.7, \kappa = 1.1441$).
  - *Exact low-noise region (Pirandola, Dec 2026 preprint `arXiv:2612.25094v1`, Corollary 2(b); also `arXiv:2607.27449v4` Theorem S12):* With $d := 1 - 1/\kappa$ and $c_b := (\sqrt{b + 1} - \sqrt{b})^2$, $Q(\mathcal{A}_{\kappa, b}) = \log_2\!\frac{\kappa}{\kappa - 1} - g_2(b)$ whenever $d + (6b + 2)d^2 \le c_b$.
  - *Best upper bounds outside the low-noise region:* For $0 < t := (\kappa - 1)b < 1/2$, data processing through $\mathcal{A}_{\kappa, b} = \mathcal{N}_{\sqrt{t}} \circ \mathcal{A}_{\kappa, 0}$ combines `PLOB17`, `NAJ19`, `FKG21`, and Mao Lin's December 2026 probe degradable-extension bound $B_{\mathrm{probe}}(\sqrt{t}) = g_2((M - 1)/2) - \log_2(etM)$ ($M = (1 - 4t^2)^{-1/2}$, `arXiv:2612.04887v1` Eq. (17)), which strictly beats both `NAJ19` across $(0, 1/2)$ and `FKG21` for $t > 0.132400$ ($\sigma > 0.363868$), leaving wide open gaps across intermediate and super-threshold parameters.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.0115 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a JSON list of candidate capacity values `[{"kappa": ..., "b": ..., "Q": ...}, ...]`:
```bash
python3 -B verify.py --check-json candidate.json
```
