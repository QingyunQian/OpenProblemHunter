# PPT Entanglement Cost of Two-Qubit Bell-Diagonal States (`op_c1fa4d3631c33896`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_c1fa4d3631c33896`**: determining the exact vanishing-error entanglement cost $E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}})$, in ebits per copy, of a two-qubit Bell-diagonal state under completely PPT-preserving channels.

## Problem Summary

Let $|\Phi_2\rangle := \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$ and $B_\sigma := (I_2 \otimes \sigma)|\Phi_2\rangle\langle\Phi_2|(I_2 \otimes \sigma)^\dagger$ for $\sigma \in \{I, X, Y, Z\}$. For any probability vector $\mathbf{p} = (p_I, p_X, p_Y, p_Z)$ ($p_\sigma \ge 0$, $\sum_\sigma p_\sigma = 1$), consider the two-qubit Bell-diagonal state
$$\rho_{\mathbf{p}} := \sum_{\sigma \in \{I, X, Y, Z\}} p_\sigma B_\sigma, \qquad F := \max_\sigma p_\sigma.$$
Its vanishing-error **PPT entanglement cost** $E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}})$ is the infimum of rates $r \ge 0$ admitting a sequence of completely PPT-preserving quantum channels $\Lambda_n$ (so that both $\Lambda_n$ and $\Gamma_{\mathrm{out}} \circ \Lambda_n \circ \Gamma_{\mathrm{in}}$ are CPTP, where $\Gamma$ denotes partial transposition on Bob's registers) satisfying
$$\lim_{n \to \infty} \left\|\Lambda_n\!\left(\Phi_2^{\otimes \lceil r n \rceil}\right) - \rho_{\mathbf{p}}^{\otimes n}\right\|_1 = 0.$$

- **Open question:** What is the exact value (or an efficiently computable single-letter characterization) of $E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}})$ for entangled mixed two-qubit Bell-diagonal states ($1/2 < F < 1$)? In particular, does $E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}})$ depend solely on the largest Bell probability $F$, or does it depend genuinely on the full spectrum $\mathbf{p}$ (separating the isotropic state $\iota_2(F)$ from the rank-$2$ dephased Bell state $\rho_2(F) = F B_I + (1-F) B_Z$)?
- **Best known bounds & late-2026 developments:**
  - *Exact boundary values:* $E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}}) = 0$ for $F \le 1/2$ (separable) and $1$ for $F = 1$ (pure Bell pair).
  - *Universal LOCC monotonicity chain:* Local bilateral Clifford permutations $(U \otimes U^*)$ fixing $B_I$ generate all of $S_3$ on $\{B_X, B_Y, B_Z\}$, yielding $\rho_2(F) \xrightarrow{\mathrm{LOCC}} \rho_{\mathbf{p}} \xrightarrow{\mathrm{LOCC}} \iota_2(F)$ and hence
    $$1 - h_2(F) \le E_{C,\mathrm{PPT}}(\iota_2(F)) \le E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}}) \le E_{C,\mathrm{PPT}}(\rho_2(F)) \le E_{C,\mathrm{LOCC}}(\rho_{\mathbf{p}}) = h_2\!\left(\frac{1 + \sqrt{1 - (2F-1)^2}}{2}\right),$$
    where the lower bound is the regularized PPT relative entropy / Rains bound (Rains 2001; Wang–Duan 2017; Barber–Pirandola 2026) and the upper bound is Fang's exact vanishing-error LOCC cost (`arXiv:2610.00187v2`, 2026). By contrast, exact (zero-error) PPT formation equals the logarithmic negativity $E_{C,\mathrm{PPT}}^{\mathrm{exact}}(\rho_{\mathbf{p}}) = \log_2 \max\{1, 2F\}$ (Audenaert–Plenio–Eisert 2003; Ishizaka 2004; Mele–Sen–Lami `arXiv:2611.41528v1`, 2026).
  - *Broadcast regularization and strict PPT-vs-LOCC separation (Parentin–Ganardi, `arXiv:2612.27193v1`, December 16, 2026):* Proved that for every full-rank bipartite state $\rho$, $E_{C,\mathrm{PPT}}(\rho) = E_{C,\mathrm{PPT},c}^{\mathrm{exact}}(\rho) = E_\kappa^{\infty,b}(\rho) := \lim_{m \to \infty} \min_{\Omega \in \mathcal{B}_m(\rho)} E_\kappa(\Omega)/m$, and reduced the $m$-pair upper bound $E_\kappa^{(m)}(\iota_d(F))$ to an $(m+1)$-variable linear program (Lemma S5.1). Evaluating exact rational primal certificates at $d = 2$ proves strict separation $E_{C,\mathrm{PPT}}(\iota_2(F)) < E_{C,\mathrm{LOCC}}(\iota_2(F))$ already at $m = 10$ ($F = 9/10$: $\le 0.713467 < 0.721928$), $m = 12$ ($F = 17/20$: $\le 0.578129 < 0.591857$), and $m = 18$ ($F = 4/5$: $\le 0.455848 < 0.468996$; $F = 17/20$: $\le 0.572935 < 0.591857$; $F = 9/10$: $\le 0.698277 < 0.721928$), while leaving a substantial gap above $1 - h_2(F)$ and no closed-form or finite-level formula.
- **Distinction from `PC-090189`:** `PC-090189` asks for the PPT *distillable entanglement* $D_{\mathrm{PPT}}(\rho_{\mathbf{p}})$ (the distillation direction $\rho_{\mathbf{p}}^{\otimes n} \to \Phi_2^{\otimes \lfloor Rn \rfloor}$, bounded above by $1 - h_2(F)$ and already solved for rank $\le 3$ by Barber–Pirandola), whereas this problem asks for the vanishing-error PPT *entanglement cost* $E_{C,\mathrm{PPT}}(\rho_{\mathbf{p}})$ (the dilution direction $\Phi_2^{\otimes \lceil rn \rceil} \to \rho_{\mathbf{p}}^{\otimes n}$, bounded below by $1 - h_2(F)$ and open across all entangled mixed Bell-diagonal states $1/2 < F < 1$, rank-$2$, rank-$3$, and full-rank alike).

## Files

- `verify.py`: Pure Python 3 standard library calibration and exact rational certificate checker (`0.0944 s` runtime) plus `--check-json` mode.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and exact rational verification suite:
```bash
python3 -B verify.py
```

Check a candidate Bell-diagonal state `p` or an exact rational Parentin–Ganardi broadcast certificate `(m, F, x, y)`:
```bash
python3 -B verify.py --check-json candidate.json
```
