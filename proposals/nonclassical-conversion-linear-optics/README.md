# Exact asymptotic passive linear-optical conversion rates for benchmark bosonic states and separation from classicality-preserving channels

Proposal package for OpenRSI Physics Commons based on the asymptotic bosonic nonclassicality conversion problem formulated from Ferrari, Lami, Theurer, and Plenio (2023), cataloged as QIQCOP [`op_dc53476a203c535b`](https://qiqc-op.com/problem/op_dc53476a203c535b/).

## Precise open questions and success criteria

Rather than asking for an unrestricted formula $R_{\mathrm{LO}}(\rho\to\sigma)$ over arbitrary finite-energy states, this proposal poses three concrete, sharply benchmarked open unknowns:

1. **(a) Single-to-two-photon Fock concentration:** Determine the exact asymptotic conversion rate $R_{\mathrm{LO}}(|1\rangle\langle 1| \to |2\rangle\langle 2|)$, currently known to satisfy
   $$\frac{1}{4} \le R_{\mathrm{LO}}(|1\rangle\langle 1| \to |2\rangle\langle 2|) \le \frac{\log_2 e}{\log_2(e^2/2)} \approx 0.765197.$$
2. **(b) Schrödinger cat-state amplification:** For even cat states $|\psi_\alpha^+\rangle \propto |\alpha\rangle + |-\alpha\rangle$ ($\alpha \in \mathbb{R}\setminus\{0\}$), determine the exact asymptotic rate $R_{\mathrm{LO}}(|\psi_\alpha^+\rangle\langle\psi_\alpha^+| \to |\psi_{\sqrt{2}\alpha}^+\rangle\langle\psi_{\sqrt{2}\alpha}^+|)$ and in particular its high-amplitude limit $\lim_{|\alpha|\to\infty} R_{\mathrm{LO}}(\psi_\alpha^+ \to \psi_{\sqrt{2}\alpha}^+) \in [\frac{1}{4}, 1]$ (currently $[0.145006, 0.851488]$ at $\alpha = 1.0$).
3. **(c) Operational separation from classicality-preserving channels:** Decide whether there exist finite-energy bosonic states $\rho$ and nonclassical finite-energy target states $\sigma$ such that $R_{\mathrm{LO}}(\rho\to\sigma) < R_{\mathrm{CP}}(\rho\to\sigma)$, where $R_{\mathrm{CP}}$ maximizes over all trace-preserving classicality-preserving channels ($\Lambda_k(\mathcal{C})\subseteq\mathcal{C}$).

**What counts as an answer:**
- For **(a)** or **(b)**: an exact analytical expression (matching numerical evaluation where irrational) together with both an explicit deterministic passive linear-optical achievability protocol and a matching converse proof (resolving (a), (b) for fixed $\alpha$ or $|\alpha|\to\infty$, or proving any strict tightening of these bounds is counted as progress).
- For **(c)**: either a rigorous proof that $R_{\mathrm{LO}}(\rho\to\sigma) = R_{\mathrm{CP}}(\rho\to\sigma)$ for all finite-energy bosonic states (with nonclassical $\sigma$), or an explicit finite-energy pair $(\rho, \sigma)$ together with a proof that $R_{\mathrm{LO}}(\rho\to\sigma) < R_{\mathrm{CP}}(\rho\to\sigma)$.

## Contents

- `issue.md` — GitHub issue body formatted strictly to `.github/ISSUE_TEMPLATE/submit-problem.yml` (12 `###` headings).
- `title.txt` — Exact `[New problem] ...` issue title.
- `verify.py` — Independent Python 3 (`numpy`/`scipy`) Fock-space passive linear-optics simulator, primal/dual $N_r$ and $N_r^M$ evaluator, conversion-rate calibrator, and `--check-json` candidate validator.
- `verification_output.txt` — Verbatim stdout from remote verification execution (`1.451s`).
- `trace/session_trajectory_redacted.jsonl` — Sanitized session log covering literature/duplicate audit, numerical calibration, and packaging.
- `SHA256SUMS` — SHA-256 digests of the tracked submission artifacts (`README.md`, `verify.py`, `verification_output.txt`, `trace/session_trajectory_redacted.jsonl`).

## Quick start

```bash
python3 -B verify.py
```

Running `verify.py` executes five independent calibration and negative-control suites in `1.451s`:

1. **Passive linear-optical unitaries and total photon-number conservation**: Cross-checks full truncated matrix exponentials $U_\lambda = \exp(\arccos\sqrt{\lambda}(a_1^\dagger a_2 - a_1 a_2^\dagger))$ against exact total-photon-number sector unitaries (`err <= 1.05e-15`), verifies exact $\hat{N}_{\mathrm{tot}}$ commutation (`0.00e+00`), binomial Fock action (`<= 5.12e-16`), and coherent-state preservation (`2.48e-16`), while confirming active squeezing $S(r)$ violates number conservation (`||[S(0.5), N]|| = 47.413`).
2. **Nonclassicality monotones $N_r$ and $N_r^M$**: Verifies exact Fock-state values $\log_2(n!e^n/n^n)$ via both primal KL optimization and Theorem 19 dual optimization ($|1\rangle = 1.44269504$ bits, $|2\rangle = 1.88539008$ bits, $|8\rangle = 2.84076835$ bits); validates zero primal-dual gap (`<= 8.38e-09`) for noisy Fock mixtures $\omega_{n,p}$ and exact closed form $p\log_2 e + (1-p)\log_2(1-p)$ for $n=1$; computes certified Theorem 19 dual lower bounds and classical-hull upper bounds for even/odd Schrödinger cat states ($\psi_{1.0}^+ \in [0.741284, 0.813425]$, $\psi_{1.0}^- \in [1.131198, 1.197681]$); and verifies Wehrl lower bounds against Fock-checked squeezed-thermal upper bounds for squeezed vacua $\zeta_r$ ($r=1.0 \implies [0.625813, 1.196314]$).
3. **Monotonicity and classicality preservation**: Confirms $N_r(\Lambda_\eta(|4\rangle\langle 4|)) \le N_r(|4\rangle\langle 4|)$ under pure-loss beam splitters ($\eta \in \{0.3, 0.5, 0.8\}$) and energy bounds $N_r \le g(\bar{n})$, and verifies 50:50 beam-splitter mixing of thermal states $\tau_{1.5}\otimes\tau_{0.8}$ reproduces exact classical thermal state $\tau_{1.15}$ (`max_diff = 3.44e-12`).
4. **Asymptotic rate bounds and open gaps**: Reproduces Fock-state dilution bounds $\omega_{j,0.5} \to |j-1\rangle$ via explicit beam-splitter Markov simulation (`[0.500000, 0.653426]` at $j=2$ narrowing to `[0.500000, 0.500351]` at $j=200$), cat amplification $\psi_\alpha^+ \to \psi_{\sqrt{2}\alpha}^+$ (`0.145006 <= R_LO <= 0.851488` at $\alpha=1.0$, beating Lund et al. `0.078918`), sign-randomized cat dilution $\psi_{\sqrt{2}\alpha}^+ \to \psi_\alpha^+ \otimes \psi_\alpha^-$ (`0.488892 <= R_LO <= 0.507376` at $\alpha=1.5$), and Hong–Ou–Mandel concentration $|1\rangle \to |2\rangle$ (`[0.250000, 0.765197]`).
5. **`--check-json` validator self-tests**: 2 positive controls (passive Hong–Ou–Mandel gadget and consistent Theorem 23 rate) and 3 negative controls (active non-unitary mode transformation, converse-violating rate, and non-unit-trace input state).

Check a candidate JSON specification directly via:

```bash
python3 -B verify.py --check-json candidate.json
```
