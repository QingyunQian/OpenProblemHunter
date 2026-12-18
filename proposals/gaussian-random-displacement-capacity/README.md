# Unconstrained Unassisted Quantum Capacity of the Single-Mode Gaussian Random-Displacement Channel

Supporting calibration suite and candidate-witness checker for the Physics Commons problem proposal asking for the exact unconstrained, unassisted quantum capacity $\mathcal{Q}(\mathcal{N}_\sigma)$ of the single-mode Gaussian random-displacement (additive Gaussian noise) channel $\mathcal{N}_\sigma$ across all noise parameters $\sigma > 0$, especially throughout the open intermediate window $\sqrt{(\sqrt{7}-1)/12} < \sigma < 1/\sqrt{2}$ ($\approx 0.370332 < \sigma < 0.707107$).

## Quick start

```bash
python3 -B verify.py
```

Running `verify.py` executes five independent calibrations in `~1.36` seconds:

1. **Channel conventions, dual minimal dilations, Fock Kraus equivalence, and Gaussian squeezing:** Verifies exact agreement between the closed-form thermal coherent information $I_c(\theta_N, \mathcal{N}_\sigma) = g(N + \sigma^2) - g(u) - g(w)$, two independent minimal two-mode Stinespring dilations ($\mathcal{A}_{1/(1-\sigma^2\text{-equiv}),0}\circ\mathcal{L}_\eta$ vs. the SUM-gate squeezed-vacuum dilation), and exact Fock-space Kraus evaluation ($\mathcal{A}_{1+\sigma^2}\circ\mathcal{L}_{1/(1+\sigma^2)}$), plus confirms single-mode Gaussian squeezing cannot beat the thermal-state rate.
2. **Capacity bounds across $\sigma \in (0, 1)$ and 4-mode symplectic check of Lin (2026):** Evaluates $L_{\mathrm{HW}}(\sigma) = [\log_2(1/(e\sigma^2))]_+$, $U_{\mathrm{HW}\text{-}\Theta}(\sigma)$, $U_{\mathrm{PLOB}}(\sigma)$, $U_{\mathrm{NAJ}}(\sigma)$, $U_{\mathrm{FKG}}(\sigma)$, and $B_{\mathrm{probe}}(\sigma)$, verifies the exact 4-mode symplectic construction and degrading map of Lin's probe extension $\mathcal{T}_{\phi_c}$ (`arXiv:2612.04887`), checks crossover points ($\sigma_1 \approx 0.363868 < \sigma_{\mathrm{exact}} \approx 0.370332$ and $\sigma_2 \approx 0.673370$), confirms slope ratio $1/3$ at $1/\sqrt{2}^-$, and verifies the strict non-zero gap across the entire open window $(\sigma_{\mathrm{exact}}, 1/\sqrt{2})$.
3. **Four physical threshold regimes:** Separates the low-noise exact regime $(0, \sigma_{\mathrm{exact}}]$ (`Pirandola 2026`, `Mele et al. 2026`), the open Gaussian-positive window $(\sigma_{\mathrm{exact}}, 1/\sqrt{e})$, the open non-Gaussian-positive window $[1/\sqrt{e}, 1/\sqrt{2})$ (where all multimode Gaussian inputs give $\le 0$ yet $\mathcal{Q}(\mathcal{N}_\sigma) > 0$), and the antidegradable zero-capacity regime $[1/\sqrt{2}, \infty)$ (entanglement-breaking for $\sigma \ge 1$).
4. **Non-Gaussian Fock-space witness beyond $1/\sqrt{e}$:** Independently constructs the three-component squeezed cat code of Lin (2026, Table S1 row 3, $\sigma^2 = 37/100$, $\alpha = 5/2$, $r = -3/5$, $p = 1/2$, $L = 150$, $D = 280$) and evaluates the exact cutoff-erasure lower bound $I_c(\rho, \mathcal{T}_{280} \circ \mathcal{N}_\sigma) = 1.5409002353 \times 10^{-3}$ bits $> 0 = L_{\mathrm{HW}}(\sigma)$.
5. **Sharp negative controls:** Rejects $\sigma \le 0$, verifies pure squeezed states yield $I_c = 0$, confirms $U_{\mathrm{FKG}}(1/\sqrt{2}) \approx 0.21442 > 0$ and $U_{\mathrm{PLOB}}(1/\sqrt{2}) \approx 0.27865 > 0$, confirms $\mathcal{T}_{\phi_c}$ loses degradability for $\sigma > 1/\sqrt{2}$, verifies zero bounds in the entanglement-breaking region ($\sigma > 1$), and verifies candidate-checker rejection of unphysical covariances and invalid capacity curves.

## Checking a candidate witness or capacity curve

`verify.py` provides CLI validation modes for both finite-support non-Gaussian lower-bound witnesses, $n$-mode Gaussian covariance states, and candidate capacity curves:

```bash
python3 -B verify.py --check-npz candidate_fock_witness.npz
python3 -B verify.py --check-json candidate_curve_or_cov.json
```

Supported payload keys:
- **Fock-space witness:** `sigma` (or `sigma2`), `codewords` (`(K, L)` orthonormal array), `weights` (`(K,)` probabilities summing to 1), and output Fock cutoff `D >= L`. Evaluates exact $I_c(\rho, \mathcal{T}_D \circ \mathcal{N}_\sigma)$ and tests whether it exceeds $L_{\mathrm{HW}}(\sigma)$.
- **Gaussian multi-use state:** `sigma`, `n_uses`, and `V_in` (`2*n_uses x 2*n_uses` covariance matrix in $V_{\mathrm{vac}} = I_2$ units).
- **Candidate capacity curve:** `sigma_grid` and `q_values`, checked against exact values on $(0, \sigma_{\mathrm{exact}}] \cup [1/\sqrt{2}, \infty)$ and rigorous bounds on $(\sigma_{\mathrm{exact}}, 1/\sqrt{2})$.

## Primary references

- A. S. Holevo and R. F. Werner, *Evaluating capacities of bosonic Gaussian channels*, Phys. Rev. A **63**, 032312 (2001), `quant-ph/9912067`.
- J. Harrington and J. Preskill, *Achievable rates for the Gaussian quantum channel*, Phys. Rev. A **64**, 062301 (2001), `quant-ph/0105058`.
- F. Caruso, V. Giovannetti, and A. S. Holevo, *One-mode bosonic Gaussian channels: A full weak-degradability classification*, New J. Phys. **8**, 310 (2006), `quant-ph/0609013`.
- S. Pirandola, R. Laurenza, C. Ottaviani, and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nat. Commun. **8**, 15043 (2017), `arXiv:1510.08863`.
- K. Sharma, M. M. Wilde, S. Adhikari, and M. Takeoka, *Bounding the energy-constrained quantum and private capacities of phase-insensitive bosonic Gaussian channels*, New J. Phys. **20**, 063025 (2018), `arXiv:1708.07257`.
- M. Rosati, A. Mari, and V. Giovannetti, *Narrow bounds for the quantum capacity of thermal attenuators*, Nat. Commun. **9**, 4339 (2018), `arXiv:1801.04731`.
- K. Noh, V. V. Albert, and L. Jiang, *Quantum capacity bounds of Gaussian thermal loss channels and achievable rates with Gottesman–Kitaev–Preskill codes*, IEEE Trans. Inf. Theory **65**, 2563–2582 (2019), `arXiv:1801.07271`.
- L. Lami, S. Khatri, G. Adesso, and M. M. Wilde, *Extendibility of bosonic Gaussian states*, Phys. Rev. Lett. **123**, 050501 (2019), `arXiv:1904.02692`.
- M. Fanizza, F. Kianvash, and V. Giovannetti, *Estimating quantum and private capacities of Gaussian channels via degradable extensions*, Phys. Rev. Lett. **127**, 210501 (2021), `arXiv:2103.09569`.
- M. Lin and K. Noh, *Exploring the quantum capacity of a Gaussian random-displacement channel using Gottesman–Kitaev–Preskill codes and maximum-likelihood decoding*, Phys. Rev. A **111**, 052445 (2025), `arXiv:2411.04277`.
- M. Subramanian, G. Zheng, and L. Jiang, *Achievable rates for concatenated square Gottesman–Kitaev–Preskill codes*, PRX Quantum **6**, 040342 (2025), `arXiv:2505.10499`.
- M. Lin, *Tighter bounds on the quantum capacity of the additive Gaussian noise channel*, `arXiv:2612.04887` (December 3, 2026).
- S. Pirandola, *Exact quantum capacities of low-noise bosonic Gaussian channels*, `arXiv:2612.25094` (December 15, 2026).
- F. A. Mele, G. Catalano, M. Fanizza, V. Giovannetti, and L. Lami, *Bosonic quantum communication beyond the thermal threshold*, `arXiv:2607.27449` (v4, December 16, 2026).
- Catalog pointer: QIQCOP Zoo record `op_1e7f431ed9013d1e`, https://qiqc-op.com/problem/op_1e7f431ed9013d1e/.

## Files

- `README.md` — proposal overview, conventions, and reproduction instructions
- `verify.py` — standalone calibration suite and candidate witness/curve checker
- `verification_output.txt` — exact stdout of `python3 -B verify.py`
- `title.txt` — proposed Physics Commons GitHub issue title
- `issue.md` — Physics Commons submission draft (`submit-problem.yml` schema)
- `trace/session_trajectory_redacted.jsonl` — redacted AI session trajectory
- `SHA256SUMS` — SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`
