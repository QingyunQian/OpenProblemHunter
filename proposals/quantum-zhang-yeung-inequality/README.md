# Quantum Validity of the Four-Party Zhang–Yeung Inequality (`op_42d3766b44e3a89b`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_42d3766b44e3a89b`**: determining whether the four-party Zhang–Yeung non-Shannon inequality holds universally for the von Neumann entropies of every finite-dimensional quantum state $\rho_{ABCD}$.

## Problem Summary

For a finite-dimensional four-party quantum state $\rho_{ABCD}$ with reduced states $\rho_R$ ($R \subseteq \{A,B,C,D\}$), von Neumann entropies $S(R) = -\operatorname{Tr}(\rho_R \log_2 \rho_R)$, mutual informations $I(X:Y) = S(X) + S(Y) - S(XY)$, and conditional mutual informations $I(X:Y\mid Z) = S(XZ) + S(YZ) - S(Z) - S(XYZ)$, define the Zhang–Yeung slack functional:
$$\Delta_{\mathrm{ZY}}(\rho_{ABCD}) := I(A:B) + I(A:CD) + 3I(C:D\mid A) + I(C:D\mid B) - 2I(C:D).$$
The open problem asks whether
$$\Delta_{\mathrm{ZY}}(\rho_{ABCD}) \ge 0$$
holds for **every** finite-dimensional quantum state $\rho_{ABCD}$, without separability, purity, stabilizer, Gaussian, or holographic assumptions.

- **Pure 4-party states, classical distributions, stabilizer states, and Gaussian states:** $\Delta_{\mathrm{ZY}} \ge 0$ holds unconditionally for all classical distributions (Zhang & Yeung 1998), stabilizer states (Linden–Matúš–Ruskai–Winter 2013; Gross & Walter 2013), bosonic Gaussian states (Rubboli et al. 2026), fermionic Gaussian states (Fanizza 2026), holographic states (Bao et al. 2015), and all pure four-party quantum states $|\psi\rangle_{ABCD}$ via the exact identity $\Delta_{\mathrm{ZY}}(\psi_{ABCD}) = I(A:B\mid C) + I(A:C\mid B) + I(A:D\mid B) + 2I(C:D\mid A) \ge 0$.
- **Gap in the basic von Neumann cone $\Sigma_4$:** The inequality is not implied by strong subadditivity and weak monotonicity; the basic-cone extreme rays in Bao–Cao–Walter–Wang (2015, Table 1, Families 7 and 8) violate $\Delta_{\mathrm{ZY}} \ge 0$ with $\Delta_{\mathrm{ZY}} = -2 < 0$ under permutation.
- **2026 five- and twelve-party breakthroughs leave four parties open:** Sun (`arXiv:2612.03820`) and Fanizza (`arXiv:2612.06097`) construct five-party pure and fully separable states violating the *conditioned* five-party Zhang–Yeung inequality, while Peng (`hexagon:2612.02058v1`) proves strict separation $\Sigma_m^* \subsetneq \Sigma_m$ for $m \ge 12$ and nonpolyhedrality for $m \ge 20$. All three explicitly confirm that the unconditioned four-party Zhang–Yeung inequality remains open.

## Files

- `verify.py`: Self-contained Python 3 (`numpy` + `scipy`) calibration, identity, and candidate-checking suite (`< 0.4 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in calibration and boundary test suite:
```bash
python3 -B verify.py
```

Validate a four-party density matrix (`density_matrix`), four- or five-party pure state (`pure_state`), or 15-component entropy vector (`entropy_vector`):
```bash
python3 -B verify.py --check-json candidate.json
```
