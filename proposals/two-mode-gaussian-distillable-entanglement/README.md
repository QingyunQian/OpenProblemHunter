# Two-Way Distillable Entanglement of Mixed Two-Mode Gaussian States

Proposal package for OpenRSI Physics Commons based on the unresolved continuous-variable entanglement-distillation rate problem for finite-energy mixed two-mode Gaussian states (Giedke–Duan–Cirac–Zoller 2001; Devetak–Winter 2005; Vidal–Werner 2002; Pirandola–Barber–Banchi–Spedalieri 2026), cataloged as QIQCOP [`op_68d6ff4ef7be1577`](https://qiqc-op.com/problem/op_68d6ff4ef7be1577/).

## Contents

- `issue.md` — GitHub issue body formatted strictly to `.github/ISSUE_TEMPLATE/submit-problem.yml` (12 `###` headings).
- `title.txt` — Exact `[New problem] ...` issue title.
- `verify.py` — Independent Python 3 (`numpy`/`scipy`) calibration suite and `--check-json` candidate verifier.
- `verification_output.txt` — Verbatim stdout from remote execution (`1.4211s`).
- `trace/session_trajectory_redacted.jsonl` — Sanitized session log covering duplicate checks, Dec 2026 arXiv primary-source audits, numerical calibration, and packaging.
- `SHA256SUMS` — SHA-256 digests of the tracked submission artifacts (`README.md`, `verify.py`, `verification_output.txt`, `trace/session_trajectory_redacted.jsonl`).

## Literature & openness summary

- **Positivity settled, exact rate open (`GDCZ01`, `ESP02`, `GC02`):** Every entangled two-mode Gaussian state is NPT ($\widetilde{\nu}_- < 1$) and distillable ($D_2(\rho_{AB}) > 0$), while Gaussian LOCC operations cannot distill any Gaussian entanglement, so non-Gaussian two-way LOCC is strictly needed.
- **Channel-state reduction (`arXiv:2612.27191v1`, Dec 2026):** Pirandola, Barber, Banchi, and Spedalieri reduce two-way quantum and secret-key capacities of single-mode phase-insensitive Gaussian channels to $D_2(\omega_N)$ and $K_2(\omega_N)$ of the channel-output Gaussian state $\omega_N$, explicitly identifying the determination of $D_2(\omega_N)$ as the central open problem.
- **Special boundaries vs. general mixed states (`arXiv:2610.06832`, `arXiv:2610.08786`, `arXiv:2610.26783`):** Pure TMSV and quantum-limited pure-loss/amplifier outputs satisfy $D_2 = I_{\mathrm{h}} = E_R^\infty$, and noisy channel outputs $\omega_N$ satisfy $D_{\mathrm{PPT}}(\omega_N) = R^\infty(\omega_N) = E_R^\infty(\omega_N) = F_{\tau,v}(N)$ strictly above $I_{\mathrm{hash}}(N)$. Whether LOCC attains $F_{\tau,v}(N)$ on $\omega_N$, and what exact formula governs general 4-invariant asymmetric and phase-sensitive mixed two-mode Gaussian states $(a, b, c_+, c_-)$, remains open.

## Verification summary

Executing `python3 -B verify.py` completes all five calibration checks in `1.4211s`:

1. **Physicality, Bargmann Fock matrix, relative entropy, and DEJMPS unitary cross-check:** Matches analytical TMSV Fock density matrix to `2.220e-16`, Williamson-basis Gaussian relative entropy $S(\rho_1\|\rho_2)$ (`0.14419946`) against truncated Fock-space operator logs (`0.14390401`, diff `2.95e-04`), and direct $16\times 16$ DEJMPS circuit against closed-form Bell recurrence to `7.772e-16`.
2. **Exact solvable boundaries:** Confirms $D_2 = I_{\mathrm{h}} = F < E_N$ on pure TMSV (`N=1.0`: `2.000000 < 2.543107`), pure-loss TMSV output (`eta=0.7, N=1.0`: `0.986845 < 1.668281`), and quantum-limited amplifier output (`kappa=1.5, N=1.0`: `0.754888 < 1.342090`).
3. **Noisy channel-output subfamily (`arXiv:2610.08786v2`, `arXiv:2610.26783v2`):** Verifies the integral gap $F_{\tau,v}(N) - I_{\mathrm{hash}}(N) > 0$ and demonstrates strictly positive certified QND `{|0>,|1>}^{\otimes 2}`-projected DEJMPS+hashing lower bounds in zero-hashing NPT regimes (`L_proj = 0.001447` for thermal loss `eta=0.5, n=0.45, N=0.8` vs `F = 0.076946`, `REE_sep = 0.089505`, `sq_G = 0.155422`, `E_N = 0.476047`).
4. **Asymmetric & phase-sensitive mixed Gaussian states:** Establishes strictly positive open brackets $0 < L_{\mathrm{best}} \le D_2(\rho_V) \le U_{\mathrm{best}}$ across zero-hashing (`[0.003454, 0.207881]` at `(2.2, 3.6, 2.3, -2.0)`) and positive-hashing (`[0.136518, 0.323993]` at `(2.5, 4.0, 2.75, -2.4)`) states, plus local symplectic and displacement invariance (`max diff = 1.066e-14`).
5. **Negative controls and `--check-json`:** Confirms $E_N = I_{\mathrm{h}} = 0$ on entanglement-breaking and positive-$\det C$ separable states, rejects unphysical covariance matrices violating $V + i\Omega_2 \succeq 0$, and passes 2 positive and 4 negative `--check-json` self-tests.

Validate a custom candidate JSON file via:

```bash
python3 -B verify.py --check-json candidate.json
```
