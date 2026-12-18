# Optimal Asymptotic Distillation Yield of Dephased $T$ States (`op_ae968c5086f34fea`)

This directory contains a Physics Commons `[New problem]` proposal and verification/protocol-checking suite for **QIQCOP `op_ae968c5086f34fea`**: determining the exact catalyst-free asymptotic distillation yield $D_T(\rho_p)$ of pure single-qubit $|T\rangle$ magic states from i.i.d. dephased inputs $\rho_p = (1-p)\tau + p Z\tau Z$ under stabilizer operations with vanishing trace-norm error.

## Problem Summary

Let $|T\rangle := \frac{|0\rangle + e^{i\pi/4}|1\rangle}{\sqrt{2}}$, $\tau := |T\rangle\langle T| = \frac{1}{2}\bigl(I + \frac{X+Y}{\sqrt{2}}\bigr)$, and $\rho_p := (1-p)\tau + p Z\tau Z = \Delta_{1-2p}(\tau)$ for $0 \le p \le 1$. The catalyst-free asymptotic stabilizer yield is
$$D_T(\rho_p) := \sup\left\{ R \ge 0 : \exists\,\{\Lambda_n\}_n,\; \lim_{n\to\infty} \frac{1}{2}\left\|\Lambda_n(\rho_p^{\otimes n}) - \tau^{\otimes\lfloor Rn\rfloor}\right\|_1 = 0 \right\},$$
where each CPTP map $\Lambda_n$ is composed solely of stabilizer ancillas, Clifford unitaries, Pauli measurements, classical feedforward, and partial trace (no magic catalyst).

- **Exact stabilizer boundary:** $\rho_p$ enters the single-qubit stabilizer octahedron $\mathrm{STAB}_1$ on $[p_*, 1-p_*]$, where
  $$p_* = \sin^2\!\left(\frac{\pi}{8}\right) = \frac{1 - 1/\sqrt{2}}{2} \approx 0.1464466094, \qquad q := 1 - p_* = \cos^2\!\left(\frac{\pi}{8}\right) \approx 0.8535533906,$$
  so $D_T(\rho_p) = 0$ on $[p_*, 1-p_*]$.
- **Strict positivity outside the octahedron ($p \in [0, p_*) \cup (1-p_*, 1]$):** Binary distillability everywhere outside $[p_*, 1-p_*]$ follows from Reichardt (2005, `quant-ph/0411036`, Steane $[[7,1,3]]$ pre-purification), while constant-overhead ($\gamma = 0$) distillation below a finite threshold follows from Wills, Hsieh, and Yamasaki (`arXiv:2408.07764v2`), yielding $D_T(\rho_p) > 0$ (pre-distilling $o(n)$ copies removes the catalytic $|T\rangle$ in `CCZ + T -> 3T`). The explicit unoptimized Garcia–Stichtenoth + $C=70$ $CCZ$ instantiation gives only $R_{\mathrm{unopt}} \sim 2\times 10^{-5}$ at $p = 0.01$.
- **Tightest published converse (Rubboli, Takagi, and Tomamichel, 2024, `arXiv:2307.08258v4`):** Along the $|T\rangle$ symmetry axis, $\rho_p$ commutes with its optimizer $\sigma_* = q\tau + (1-q)Z\tau Z \in \mathrm{STAB}_1$, making the relative entropy of magic additive:
  $$D_T(\rho_p) \le \frac{\mathfrak{D}(\rho_p)}{\mathfrak{D}(\tau)} = \frac{(1-p)\log_2\frac{1-p}{q} + p\log_2\frac{p}{1-q}}{-\log_2 q} \quad (0 \le p < p_*),$$
  which evaluates at $p = 0.01$ to $0.7576586985$, strictly tighter than the generalized-robustness bound $\log_2\Lambda^+(\rho_{0.01})/\mathfrak{D}(\tau) = 0.9365297468$ of Seddon et al. (2021, `arXiv:2002.06181`). Note that odd-dimensional qudit channel/state thauma bounds (`arXiv:1812.10145`, `arXiv:1903.04483`) do not apply directly to qubits, and $\alpha < 1$ Rényi monotones lack trace-norm asymptotic continuity.
- **2026 developments (`arXiv:2603.18560v1`, `arXiv:2605.30108v1`, `arXiv:2410.14547v3`, `arXiv:2608.09727`, `arXiv:2609.26691v3`, `arXiv:2610.06535v1`):** Quantum quadratic residue codes, sublinear Hadamard-test protocols ($\gamma > 1$), one-shot catalytic reductions, binary-extension algebraic-geometry codes, good qLDPC transversal constructions, and finite-size magic factories leave the exact constant $D_T(\rho_p)$ open.

## Files

- `verify.py`: Self-contained Python 3 + NumPy verification suite and JSON checker (`< 0.2 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in calibration and boundary test suite:
```bash
python3 -B verify.py
```

Validate a triorthogonal binary matrix (`triorthogonal_protocol`), small CPTP stabilizer channel (`kraus_channel`), or rate bound interval (`rate_claim`):
```bash
python3 -B verify.py --check-json candidate.json
```
