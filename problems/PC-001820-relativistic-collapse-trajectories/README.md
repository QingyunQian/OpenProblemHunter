# PC-001820: Relativistic Collapse Ensembles and Partial Trajectory No-Go for the Gundhi–Diósi–Carlesso Master Equation

**Claim:** **Partial result** — (i) **Single-surface construction (Theorem 1, NOT a trajectory unraveling):** the GDC noise-averaged CPTP density-operator map (without the non-positive normal-ordering prescription on observables) admits explicit, Lorentz-invariant, Tomonaga–Schwinger-integrable, foliation-independent, Born-weighted **single-surface pure-state ensembles** $\hat V_{\Sigma_0}^\Sigma[\phi; S]$, which use a separate measure $\mathbb{P}_\Sigma$ on each surface and therefore do **not** satisfy conditions (ii)–(iii) for one consistent trajectory probability space; and (ii) **Partial no-go (Theorems 2–5):** four specified classes are obstructed under explicit assumptions—linear Gaussian unravelings (Theorem 2), fixed-measure Girsanov nonlinear TS equations (Theorem 3), adapted martingale-consistent linear Kraus unravelings under the thin-bubble / quasi-static $|\rho_{12}|\to 1$ limit and the single-wavenumber ($k_0 \to \infty$) recoherence setting (Theorem 4), and causal past-lightcone auxiliary-space dilations (Theorem 5)—while general state-dependent or nonlinear unravelings not of fixed-measure Girsanov type and regimes outside those limits remain open.

## Main Theorems

1. **Theorem 1 (Single-Surface Born-Rule Ensembles — Explicit Single-Surface Construction):** For every Lorentz-invariant complex symmetric kernel $S(x-y)$ with $\begin{pmatrix}G & S \\ S^* & G\end{pmatrix} \ge 0$ (maximally localizing at $S = -G$), the explicit operator $\hat V_{\Sigma_0}^\Sigma[\phi; S]$ yields normalized states $|\psi_\Sigma[\phi]\rangle$ and surface-dependent Born-rule measures $d\mathbb{P}_\Sigma[\phi] = \|\hat V_{\Sigma_0}^\Sigma[\phi; S]|\psi_0\rangle\|^2 d\mathbb{Q}[\phi]$ satisfying exact Tomonaga–Schwinger integrability and foliation independence (`1.11e-16`), exact single-surface Born averaging (`7.85e-17`–`1.28e-15`), and exponential variance collapse (`52.51x` reduction even with non-commuting $\hat H_0 \neq 0$). Because these measures do not patch into a single probability space across surfaces, Theorem 1 does not give a YES answer to trajectory unraveling.
2. **Theorem 2 (Exact Collapse–Martingale Dichotomy for Linear Gaussian Unravelings):** Kolmogorov/martingale consistency $\mathbb{P}_{\Sigma_2}|_{\mathcal{F}_{\Sigma_1}} = \mathbb{P}_{\Sigma_1}$ holds iff $B(x,y) = C(x,y) = 0$ for all $x \neq y$; combined with $0 \le B \le G$ and Schwartz's diagonal-support theorem, every Lorentz-invariant non-Markovian kernel with $\operatorname{ess\,inf}_q \mathcal{G}(q) = 0$ (including GDC's $\exp(-(q^2)^2/\beta^4)$ and Pearle's $\theta(-q^2)e^{a^2 q^2}$) forces $S \equiv G$ (purely random unitary, zero collapse).
3. **Theorem 3 (Tomonaga–Schwinger Non-Integrability of Fixed-Measure Girsanov-Shifted Nonlinear Collapse):** Fixing a surface-independent measure $\mathbb{Q}$ via a state-dependent Girsanov shift yields an exact non-zero commutator $\left[\frac{\delta}{\delta\Sigma(y)}, \frac{\delta}{\delta\Sigma(x)}\right]|\psi_\Sigma[w]\rangle = 4\gamma^{3/2}\operatorname{Cov}_{\psi_\Sigma}(\hat Q(x),\hat Q(y))[w(y)(\hat Q(x)-\langle\hat Q(x)\rangle) - w(x)(\hat Q(y)-\langle\hat Q(y)\rangle)]|\psi_\Sigma\rangle + O(\gamma^2) \neq 0$ on entangled states even in the Markovian limit (plus $O(\gamma)$ non-Markovian foliation failure even at $w \equiv 0$).
4. **Theorem 4 (Obstruction for Adapted Martingale-Consistent Linear Kraus Unravelings Under Explicit Regime Hypotheses):** Establishes (a) the operator-martingale data-processing bound (covering singular/projective Kraus operators via Moore–Penrose pseudoinverse), (b) spacelike bubble non-positivity of $\mathcal{E}_{f|A} = \Phi_{R_1\cup R_2}\circ\Phi_{R_1}^{-1}$ and a spacelike Bell unitarity-forcing bound in the thin-bubble / quasi-static $|\rho_{12}|\to 1$ limit, and (c) the **Lorentz-Invariant Light-Cone Recoherence Lemma** in the single-wavenumber ($k_0 \to \infty$) setting ($s_{k_0}(2\pi/k_0)/s_{k_0}(\pi/k_0) = O(k_0^{-4}) \to 0$, explicitly $\frac{\pi^2}{8}\beta^4 k_0^{-4}$ for GDC, verified to 6 digits `1.176551e-6` vs `1.176549e-6`), blocking permanent collapse under those stated hypotheses.
5. **Theorem 5 (Auxiliary-Space Dilations & Paley–Wiener Obstruction):** Proves causal auxiliary-detector dilations leave conditional matter states strictly mixed (purity `0.7427 < 1`), and proves via Paley–Wiener Theorem XII that neither GDC's $\exp(-(q^2)^2/\beta^4)$ nor Pearle's $\theta(-q^2)e^{a^2 q^2}$ admits any causal past-lightcone factorization $G = g * \tilde g$.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof (Theorems 1–5, 16 verified references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy`/`mpmath` verification suite (9 test suites, `-W error`).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
