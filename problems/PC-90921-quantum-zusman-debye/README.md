# PC-90921: Asymptotics, All-Order High-Barrier Structure, and Matsubara Obstruction for the Quantum Zusman Debye Series

This directory contains a complete, independently verified solution to **Part 1** and exact all-order partial results and structural obstruction theorems for **Part 2** of Physics Commons open problem **PC-90921** (GitHub issue #7888).

## Scope (`partial result`)

- **Part 1 — Completely Solved:**
  1. Rigorous proof that $\mathcal{A}_Q^{(T)}/\mathcal{A}_{\mathrm{cl}} = g_2(\chi,\bar b) + \mathcal{O}(\ell^{-1})$ as $\ell = \beta\Lambda \to \infty$ at fixed $\chi = \beta^2\hbar\omega_c\Lambda \in (0,\infty)$, $\bar b = \epsilon/\Lambda \in (-1,1)$, and $\delta = \beta\Delta > 0$ with cutoff $T(\ell) = \beta\hbar\ell^{1/2}$, using the exact holomorphic decomposition $Q_{\mathrm{D}}(\beta\hbar u)/\hbar = \ell u(1-u) + \chi K(u) + R_\ell(u;\chi)$ ($|R_\ell| = \mathcal{O}(\chi^2/\ell)$).
  2. Exact closed-form small-$\chi$ asymptotic law in $\mathcal{C}_1$ (anomalous $\chi^{1/3}$ scaling):
     $$g_2(\chi,\bar b) - 1 = -\frac{1-\bar b^2}{2\pi}\left(\frac{4}{3}\right)^{1/3}\Gamma\!\left(\frac{2}{3}\right)\chi^{1/3} + \mathcal{O}\!\left(\chi\ln\frac{1}{\chi}\right) \qquad (\chi\to 0^+).$$
  3. Exact closed-form large-$\chi$ asymptotic law in $\mathcal{C}_1$ for all $\bar b \in (-1,1)$ ($r_0 = \frac{1+\bar b}{4}$, $r_1 = \frac{1-\bar b}{4}$):
     $$g_2(\chi,\bar b) = \frac{\pi(1-\bar b^2)}{16\sqrt{\ln(\csc\pi r_0)\ln(\csc\pi r_1)}}\exp\!\left(-\frac{\zeta(3)-\operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{4\pi^3}\chi\right)\bigl[1 + \mathcal{O}(\chi^{-1})\bigr] \qquad (\chi\to\infty),$$
     with exact cancellation of the $\mathcal{O}(\chi^{-1})$ term at $\bar b = 0$ (leaving $\mathcal{O}(\chi^{-2})$).

- **Part 2 — Exact All-$n$ Partial Results & Structural Obstruction:**
  1. Exact limiting $2n$-bounce action $\mathcal{F}_{2n,A}(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1;\chi,\bar b) = -\chi\sum_{0\le p<q\le 2n-1}(-1)^{p+q}K(\sigma_q-\sigma_p) - \chi K(\tau_p)$ and rigorous proof of $\tilde k_{2n,A}^{(T)}/(\tilde k_2\mathcal{A}_{\mathrm{cl}}^{n-1}) = g_n(\chi,\bar b) + \mathcal{O}(\ell^{-1})$ for every fixed $n \ge 2$, together with exact cubic diffusive positivity and an operator-theoretic global minimum theorem via the Schatten-$2n$ Hölder inequality.
  2. Exact closed-form large-$\chi$ asymptotic law for **all $n \ge 2$ and all $\bar b \in (-1,1)$** via $2\times 2$ block-circulant diagonalization (simplifying at $\bar b = 0$ to the digamma product $\prod_{m=1}^{n-1}\mu(m/2n)^{-1}$ with $\mu(u) = \psi(\frac{1}{2}) - \frac{1}{2}\psi(\frac{1}{2}-u) - \frac{1}{2}\psi(\frac{1}{2}+u)$ and exponent $\Delta_n(\bar b) = (1 - \frac{1}{n})\frac{\zeta(3) - \operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{2\pi^3}$). This establishes exponential non-geometric growth $g_3/g_2^2 \to \infty$ as $\chi\to\infty$ and the exact finite large-$\chi$ convergence radius $1/R(\bar b)$ ($1/R(0) = 2.6357387\dots$, $1/R(\pm 0.5) = 2.7904865\dots$).
  3. Rigorous proof of an infinite-rank Matsubara obstruction: in the $\ell\to\infty$ fixed-$\chi$ limit, $C(t) = (4\ell - 2i\chi)e^{-\frac{\chi}{\ell}t} - \frac{2\chi}{\pi}\ln(1-e^{-2\pi t})$ has Matsubara spectral density $S_{\mathrm{Mats}}(\omega) = \frac{2\chi}{\omega^2}[\frac{\omega}{2}\coth(\frac{\omega}{2})-1]$ with infinitely many poles at $\omega = \pm 2\pi i k$, ruling out any finite-dimensional linear Markovian Fokker–Planck or Langevin realization for any $\chi > 0$.
  4. Proof that the fourth-order $B$-type ratio $\tilde k_{4B}/\tilde k_2$ persists at $\mathcal{O}(\chi\mathcal{A}_{\mathrm{cl}})$ as $\ell\to\infty$, distinguishing exact Debye HEOM full rates from $R_A$ at finite and large $\chi$.
  5. **Remaining open question:** Whether an exact non-Markovian fixed-dimension formula exists for $g_n(\chi,\bar b)$ and $R_A(\chi,\bar b,\mathcal{A}_{\mathrm{cl}})$ at arbitrary finite $\chi > 0$ for all $n \ge 2$.

## Files

- `proof.md` — Complete rigorous proofs of all theorems, propositions, and corollaries.
- `verify_all.py` — Self-contained Python/NumPy/SciPy verification script checking all 6 test suites on CPU in under 60 seconds.
- `verification_output.txt` — Captured verbatim output of `verify_all.py`.
- `log.md` — Research development and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory with timestamps.
- `SHA256SUMS` — SHA-256 integrity manifest for all files in this directory.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
