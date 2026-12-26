# PC-90981: Modulo-Three Poisson Defect Law in a Narrow Hard-Disk Channel

**Verdict:** **PROVED** (Affirmative). There exists a unique constant $c = (c_A + c_B)/3 \in (0, \infty)$ ($c \approx 9.91$, with $c_A \approx 15.12$ and $c_B \approx 14.61$) such that for every fixed $x \in \mathbb{R}$ and both residues $j \in \{1, 2\}$,
$$
\lim_{k \to \infty} R_{k, j}\!\left(\frac{\log(6k) + x}{\Delta}\right) = \frac{E_j(c e^{-x})}{E_0(c e^{-x})}.
$$

## Contents

- `proof.md` — Complete, publication-grade proof via the reflected one-disk transfer operator $\widetilde{U}_p$, wall-reflection parity decomposition $H_+ \oplus H_-$, two-ball concentric first-return Schur complement $\mathcal{F}_p^{\pm}(\lambda) = \mathcal{F}_p^{(0)}(\lambda) + D_p^{\pm}(\lambda)$, conjugated Hilbert–Schmidt convergence $\widetilde{\mathcal{K}}_p^{\mathrm{bulk}} \to \widetilde{K}_{\mathrm{bulk}}$, exact scalar Grushin perturbation for the six leading eigenvalues, and Riesz–Dunford trace-norm remainder control.
- `verify_all.py` — Deterministic, self-contained Python verification suite (7 independent checks, ~3.5s runtime).
- `verification_output.txt` — Captured output of `python3 verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted reasoning and verification trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files in this directory.

## Quick Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
