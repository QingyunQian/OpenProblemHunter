# Energy-Constrained Unassisted Quantum Capacity of a Bosonic Thermal Attenuator (`op_b65cf15705065d81`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_b65cf15705065d81`**: determining the exact **energy-constrained** unassisted quantum capacity $Q(\Phi_{\eta,\nu}, N_S)$ of the single-mode bosonic thermal attenuator $\Phi_{\eta,\nu}$ for finite bath photon number $\nu > 0$ and finite mean input photon budget $0 < N_S < \infty$.

## Problem Summary

For beam-splitter transmissivity $\eta \in (0, 1)$ and thermal bath mean photon number $\nu \in (0, \infty)$, the single-mode phase-insensitive bosonic thermal attenuator $\Phi_{\eta,\nu}$ mixes an input signal mode $a$ with an independent thermal environment mode $e$ in the Gibbs state $\tau_\nu = \sum_{k=0}^\infty \frac{\nu^k}{(\nu+1)^{k+1}} |k\rangle\langle k|$ via $a_{\mathrm{out}} = \sqrt{\eta}\,a + \sqrt{1-\eta}\,e$, discarding the reflected output. Under an average input photon-number budget $\le N_S$ per use ($0 < N_S < \infty$), the energy-constrained unassisted quantum capacity is given by the regularized coherent information
$$Q(\Phi_{\eta,\nu}, N_S) = \lim_{n \to \infty} \frac{1}{n} \sup_{\substack{\rho_{A^n} \ge 0,\ \operatorname{Tr}\rho_{A^n}=1 \\ \operatorname{Tr}[\rho_{A^n}\sum_{j=1}^n \hat{n}_j] \le n N_S}} I_c(\rho_{A^n}, \Phi_{\eta,\nu}^{\otimes n}),$$
measured in qubits per channel use (with no classical communication or entanglement assistance).

- **Open question:** Determine the exact value of $Q(\Phi_{\eta,\nu}, N_S)$ across the unresolved non-antidegradable finite-energy parameter space $\eta_{\mathrm{AD}}(\nu) := \frac{2\nu+1}{2\nu+2} < \eta < 1$, $\nu > 0$, $0 < N_S < \infty$ outside Zhuang's December 2026 golden-ratio sufficient region for exact thermal-product optimality (`arXiv:2612.27473v1`, Theorem 2), which includes both intermediate transmissivities at every energy and low-to-moderate photon budgets $0 < N_S < N_*^{\mathrm{Zhuang}}(\eta, \nu)$ on high-transmissivity links.
- **Why distinct from unconstrained thermal-attenuator entries (`PC-000249`, `PC-006350`, `PC-006351`):** Existing Physics Commons entries address the *unconstrained* limit $N_S \to \infty$. At finite energy $N_S < \infty$, qualitatively distinct phenomena occur: multimode thermal time-sharing strictly outperforms single-mode thermal inputs (`NPJ20`, Theorem 1), and even on fixed links where product thermal states attain the exact high-energy and unconstrained capacity (e.g., $\eta = 0.8$, $0 < \nu \le 0.00146888$), at $N_S = \nu$ a single-mode non-Gaussian state strictly outperforms every multimode Gaussian block (`arXiv:2612.27473v1`, Theorem 3).

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`< 0.1 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and benchmark suite:
```bash
python3 -B verify.py
```

Validate a JSON table of candidate capacity values `{ "points": [ { "eta": ..., "nu": ..., "N_S": ..., "Q": ... } ] }`:
```bash
python3 -B verify.py --check-json candidate.json
```
