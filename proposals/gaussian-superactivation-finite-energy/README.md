# Finite-Energy Superactivation of Single-Mode Gaussian Amplifiers and Additive-Noise Channels

Supporting calibration suite and candidate-witness checker for the Physics Commons problem proposal asking whether any single-mode phase-insensitive bosonic Gaussian amplifier ($\tau > 1$) or additive Gaussian noise channel ($\tau = 1$) with zero finite-energy quantum capacity can be superactivated when used in parallel with a two-mode positive-partial-transpose (PPT) Gaussian channel of zero quantum capacity.

## Quick start

```bash
python3 -B verify.py
```

Running `verify.py` executes six independent calibrations in ~0.025 seconds:

1. **Single-mode $\mathcal{G}_{\tau, y}$ conventions and minimal pure dilations:** Verifies the covariance mapping $V \mapsto \tau V + y I_2$ ($\tau \ge 1$, $y \ge \tau - 1$) and confirms that two independent minimal two-mode pure Stinespring dilations of the additive-noise channel $\mathcal{B}_y$ (factorized pure-loss plus quantum-limited amplifier $\mathcal{A}_{1/\eta, 0} \circ \mathcal{L}_\eta$ vs. the SUM-gate two-squeezed-vacuum dilation) yield identical coherent information to `< 1e-12` bits.
2. **Capacity bounds and antidegradability threshold:** Verifies the known lower and upper bounds on $\mathcal{B}_y$ (Holevo–Werner thermal bound, Pirandola 2026 low-noise exactness ceiling $y \le (\sqrt{7}-1)/6$, Lin 2026 closed-form probe bound $B_{\mathrm{probe}}(\sigma)$ cross-checked against its 4-mode symplectic dilation, FKG21 flagged-extension bound, and NAJ19 data-processing bound) and on thermal amplifiers $\mathcal{A}_{g, N_{\mathrm{amp}}}$, confirming the antidegradability zero-capacity threshold $y \ge \tau$.
3. **Two-mode PPT Gaussian helper calibrations (`SSY11`, `LTA+19`):** Verifies exact symplecticity, complete positivity (CP), and PPT eigenvalues $\{0, 0, 2\sqrt{2}, 2\sqrt{2}\}$ for Smith–Smolin–Yard's boundary channel $\mathcal{H}_0$, the two-parameter `LTA+19` PPT family $S_{\mathrm{PPT}}(a, b)$ at both boundary and interior parameters, and exact agreement between explicit literature dilations and an automatic symplectic-Gram–Schmidt dilation constructor.
4. **Superactivation baselines (`SSY11`, `LTA+19`):** Reproduces Smith–Smolin–Yard superactivation for $\mathcal{L}_{1/2} \otimes \mathcal{H}_0$ (`0.050033` bits at $c = 3.19$, `58.28` photons; `0.060003` bits at $c = 5.8$, `810.09` photons) and the `LTA+19` 3-parameter superactivation baseline on $S_{\mathrm{PPT}} \otimes \mathcal{L}_{1/2}$.
5. **Finite-energy non-activation checks:** Evaluates $\mathcal{G}_{\tau, y} \otimes \mathcal{H}_0$ across representative antidegradable additive-noise ($\tau = 1, y \ge 1$) and thermal-amplifier ($\tau > 1, y \ge \tau$) channels on the `SSY11` and `LTA+19` finite-energy Gaussian input families, confirming $I_c \le 0$ throughout.
6. **Negative controls:** Confirms rejection of unphysical channels ($y < |\tau - 1|$), entanglement-breaking channels ($y \ge 1 + \tau$, matching `LTA+19` Theorem 9), non-PPT helpers, unphysical input covariance matrices ($V_{\mathrm{in}} + i\Omega \not\succeq 0$), and non-antidegradable channels ($y < \tau$, which have $Q_{\mathrm{fin}} > 0$ by Mele et al. `arXiv:2607.27449v4`).

## Checking a candidate witness

A candidate Gaussian superactivation witness $(\mathcal{G}_{\tau, y}, \mathcal{H}, \rho_{\mathrm{in}})$ specified in JSON or NPZ (`tau`, `y`, `X_H`, `Y_H`, `V_in`, optional `m_in`, `S_H`, `n_uses`, with each channel use ordered as `(G_{tau, y} mode, H mode 1, H mode 2)`) can be checked directly:

```bash
python3 -B verify.py --check-json candidate.json
python3 -B verify.py --check-npz candidate.npz
```

The checker verifies $\tau \le y < 1 + \tau$ (antidegradable and non-entanglement-breaking), the $4\times 4$ CP and PPT matrix inequalities on $(X_H, Y_H)$, Robertson–Schrödinger uncertainty physicality and finite mean photon number $E < \infty$ of $V_{\mathrm{in}}$, builds or validates the pure Stinespring dilation of $\mathcal{H}$, and evaluates the exact per-use coherent information $I_c((\mathcal{G}_{\tau,y} \otimes \mathcal{H})^{\otimes n}, \rho_{\mathrm{in}}) / n$.

## Primary references

- G. Smith, J. A. Smolin, and J. Yard, *Quantum communication with Gaussian channels of zero quantum capacity*, Nature Photonics **5**, 624–627 (2011), `arXiv:1102.4580`.
- Y. Lim, R. Takagi, G. Adesso, and S. Lee, *Activation and superactivation of single-mode Gaussian quantum channels*, Phys. Rev. A **99**, 032337 (2019), `arXiv:1901.03147`.
- M. Fanizza, F. Kianvash, and V. Giovannetti, *Estimating quantum and private capacities of Gaussian channels via degradable extensions*, Phys. Rev. Lett. **127**, 210501 (2021), `arXiv:2103.09569`.
- F. A. Mele, G. Catalano, M. Fanizza, V. Giovannetti, and L. Lami, *Bosonic quantum communication beyond the thermal threshold*, `arXiv:2607.27449v4` (v4, December 2026).
- M. Lin, *Tighter bounds on the quantum capacity of the additive Gaussian noise channel*, `arXiv:2612.04887` (December 2026).
- S. Pirandola, *Exact quantum capacities of low-noise bosonic Gaussian channels*, `arXiv:2612.25094` (December 2026).
- Catalog pointer: QIQCOP Zoo record `op_7388956ad5c7eb27`, https://qiqc-op.com/problem/op_7388956ad5c7eb27/.

## Files

- `README.md` — proposal overview, conventions, and reproduction instructions
- `verify.py` — standalone calibration suite and candidate witness checker
- `verification_output.txt` — exact stdout of `python3 -B verify.py`
- `title.txt` — proposed Physics Commons GitHub issue title
- `issue.md` — Physics Commons submission draft (`submit-problem.yml` schema)
- `trace/session_trajectory_redacted.jsonl` — redacted AI session trajectory
- `SHA256SUMS` — SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`
