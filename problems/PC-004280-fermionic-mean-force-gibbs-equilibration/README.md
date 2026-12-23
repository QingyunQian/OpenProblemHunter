# PC-004280: Partial Result — Dynamical Equilibration to the Mean-Force Gibbs State in Interacting Fermionic Open Systems

**Claim:** **Partial result** establishing exact necessary obstructions (dark modes and out-of-band bound states) and two rigorous sufficient equilibration regimes—**Theorem 2** (non-perturbative in primary tunneling $\lambda \neq 0$ and interaction $U$ at arbitrary $`\beta > 0`$, **perturbative in the residual RC width $`0 < \kappa < \kappa_0`$**) and **Theorem 3** (allowing fixed interaction $U$ and strong hybridization $`\Gamma_\sigma \gg |U|`$ in the **high-temperature / wide-band limit** with small parameter $1/\Lambda$, fixed $`\tau_0 = \beta\Lambda > 0`$, $\beta U \ll 1$, and leading stationary state $`I/d_S`$)—under which every parity-symmetric initial state converges in trace norm to the exact coupled grand-canonical KMS restriction $`\rho_{\mathrm{MFGS}}`$ in the reservoir thermodynamic limit.

## Main Theorems & Results

1. **Infinite-Volume Klein $`C^*`$-Isomorphism & Araki KMS Limit (Propositions 1.1–1.2):** Establishes the exact infinite-volume $`C^*`$-isomorphism $`\Phi_K: \mathrm{CAR}(\mathfrak{h}_S \oplus \mathfrak{h}_R) \xrightarrow{\sim} \mathcal{B}(\mathcal{F}_S) \otimes \mathrm{CAR}(\mathfrak{h}_R)`$, identifying parity-symmetric CAR product states with ordinary tensor products and proving existence, uniqueness, parity symmetry, and thermodynamic-limit trace-norm convergence of $`\rho_{\mathrm{MFGS}}`$.
2. **Theorem 1 & Lemma 2.1 (Exact Necessary Obstructions: Dark Modes & Bound States):** Proves the exact $`\mu`$-independent parity-reduced commutant equivalence $`\{K_S, \tilde{X}_\sigma, \tilde{X}_\sigma^\dagger\}' = \mathbb{C}I \iff \{H_S, X_\sigma, X_\sigma^\dagger\}' \cap \mathcal{B}_{\mathrm{even}}(\mathcal{F}_S) = \mathbb{C}I \iff \{H_S, N_S, X_\sigma, X_\sigma^\dagger\}' = \mathbb{C}I`$. Proves that failure of irreducibility yields an exact even constant of motion and permanent trace-norm memory (illustrated by the interacting symmetric DQD), and proves the general Liouvillian bound-state obstruction plus exact Weinstein–Aronszajn threshold $`|\lambda| > D/\sqrt{2}`$ for compactly supported continua.
3. **Theorem 2 (Regime I — Structured $`K`$-Mode RC Continuum: Arbitrary $`\lambda \neq 0, U, \beta > 0`$, Perturbative in Residual Width $`\kappa < \kappa_0`$):** Using the fermionic RC chain `[SSSE18]` and proving an exact infinite-volume unitary equivalence (zero 1p bound states for all $`\kappa > 0`$) plus a universal full-spectrum Level Shift gap $`\gamma_{\mathrm{LSO}} > 0`$ **without any non-degeneracy assumption on $`H_S`$** via backward commutator induction (extending `[DJ03, BBJPP26]`), establishes an explicit Rouché threshold $`\kappa_0 > 0`$ (`5.36e-5` for DQD, `1.41e-4` for SIAM) guaranteeing trace-norm convergence to $`\rho_{\mathrm{MFGS}}`$ deep in the non-perturbative regime ($`\|\rho_{\mathrm{MFGS}} - \tau_S^{\mathrm{bare}}\|_1 = 0.6916`$).
4. **Theorem 3 (Regime II — Broad Analytic Non-Secular Continuum: High-Temperature / Wide-Band Limit in $`1/\Lambda`$):** Accommodates arbitrary fixed hybridization $`\Gamma_\sigma = 2\pi\lambda^2 J_\sigma(\mu) > 0`$ (including $`\Gamma_\sigma \gg U`$) and fixed $U$ at fixed $`\tau_0 = \beta\Lambda > 0`$ in the asymptotic limit $`\Lambda > \Lambda_0`$ ($`\beta = \tau_0/\Lambda \to 0`$, enforcing $`\beta\|H_S-\mu N_S\| < \pi/4`$, $\beta U \ll 1$, and leading stationary state $`I_{\mathcal{F}_S}/d_S`$), proving a strict GKSL gap $`\gamma_{\mathrm{GKSL}} > 0`$ and explicit Rouché trace-norm equilibration bound $`M_{\mathrm{II}}\varepsilon_\Lambda < 1`$.
5. **Theorem 4 & 7-Module Independent Verification (`verify_all.py`):** Verifies Klein/Araki–Wyss identities, full-spectrum Level Shift operator (`1.44e-15`), RC normalization (`2.22e-16`), explicit Theorem 2 & 3 bounds (`O(1/\Lambda)` ratios `1.997, 1.999, 2.000`), exact $M=\infty$ fermionic HEOM real-time equilibration of interacting DQD ($`U=3.0, \lambda=1.2`$, `< 3.2e-9`) and fully degenerate PH-symmetric spinful SIAM ($`U=4.0, \varepsilon_d=-2.0, \lambda=1.2`$, `< 1e-7`) plus monotonic finite-$`M`$ coupled Gibbs convergence, dark-mode memory (`2.000000`), and semi-elliptical bound-state oscillation (`0.44791` vs exact `4 Z_b^2 = 0.44444`).

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof (24 verified opened references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` verification suite (7 modules, `-W error`).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
