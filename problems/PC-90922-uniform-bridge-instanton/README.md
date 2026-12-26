# PC-90922: Uniform $\mathcal{O}(\hbar^{1/2})$ Accuracy of the $2N$-Time Bridge-Mediated Instanton Across Simultaneous Multi-Bridge Crossings

## Verdict

**PROVED (Affirmative, with sharp $\hbar^{1/2}$ exponent and explicit cutoff-window remark).**

Under assumptions **(i)–(v)** of PC-90922 (with the flat plateau $w \equiv 1$ of the smooth energy cutoff covering the instanton tunneling energies on $\mathcal{D}$, i.e., $E_{\max} > \sup_{\boldsymbol{\varepsilon}\in\mathcal{D}} E_{\mathrm{inst}}^{(N)}(\tilde{\beta};\boldsymbol{\varepsilon})$), there exist constants $C > 0$ and $\hbar_0 > 0$, independent of $\hbar$ and $\boldsymbol{\varepsilon}$, such that for all $N \ge 2$, $f \ge 1$, Condon or non-Condon couplings, and all $0 < \hbar < \hbar_0$:
$$\sup_{\boldsymbol{\varepsilon} \in \mathcal{D}} \left| \frac{k_{\mathrm{U,direct}}^{(N)}(\tilde{\beta}; \boldsymbol{\varepsilon})}{k_{\mathrm{ref}}^{(N)}(\tilde{\beta}; \boldsymbol{\varepsilon})} - 1 \right| \le C\,\hbar^{1/2}.$$

Furthermore:
- The $\hbar^{1/2}$ exponent is **sharp** at the simultaneous $N$-bridge crossing $\boldsymbol{\varepsilon} = \mathbf{0}$, with exact leading coefficient $c_{1/2}(\mathbf{0})$ (Theorem 5 in `proof.md`) verified to $< 0.1\%$ against exact quantum scattering + resolvent calculations for both Condon ($c_{1/2}(\mathbf{0}) = -1.882643$) and non-Condon ($c_{1/2}(\mathbf{0}) = -1.659343$) couplings.
- Strictly inside any non-crossing face (bounded away from all face-switching seams), odd boundary moments cancel and the relative error improves to $\mathcal{O}(\hbar)$.
- **Cutoff-placement remark (Remark 2.1 in `proof.md`):** Lowering a bridge ($\varepsilon_j < 0$) at fixed $\tilde{\beta}$ slightly raises $E_{\mathrm{inst}}^{(N)}(\tilde{\beta};\boldsymbol{\varepsilon}) > E_{\mathrm{inst}}(\tilde{\beta})$. For any fixed $E_{\max} > E_{\mathrm{inst}}(\tilde{\beta})$, $E_{\max} > \sup_{\mathcal{D}} E_{\mathrm{inst}}^{(N)}$ holds automatically for sufficiently small $\varepsilon_- > 0$; conversely, placing $E_{\max}$ strictly inside $(E_{\mathrm{inst}}(\tilde{\beta}), \sup_{\mathcal{D}} E_{\mathrm{inst}}^{(N)})$ introduces a trivial cutoff factor $w(E_{\mathrm{inst}}^{(N)}) < 1$ in $k_{\mathrm{ref}}^{(N)}$ unrelated to the bridge instanton ansatz.

## Key Proof Components (`proof.md`)

1. **Exact Nonresonant Spectral-to-Laplace Identity & Nontrapping Contour Shift (Proposition 1):** Uses finite-rank $w(\hat{H}_{\mathrm{R}})$, uniform bridge resolvent gap $\ge \delta_E/2$, classical nontrapping **(ii)**, Cauchy shift $z \mapsto z - \tau_{\mathrm{B}}''$ under **(iii)**, and global $\mathcal{O}(e^{-c/\hbar})$ tail suppression under **(iv)**.
2. **Uniform Cutoff Elimination (Proposition 2):** Exact Fourier–WKB representation proves $\hat{K}_{\mathrm{R}}(\tau_{\mathrm{R}}) w(\hat{H}_{\mathrm{R}}) = \hat{K}_{\mathrm{R}}(\tau_{\mathrm{R}})(1 + \mathcal{O}(\hbar^\infty))$ whenever $E_{\max} > \sup_{\mathcal{D}} E_{\mathrm{inst}}^{(N)}$.
3. **No Conjugate Points & Uniform Short-Time Van Vleck Expansion (Proposition 3):** Morse index argument on Euclidean segments from **(iv)** plus rescaled BVP/Hadamard expansion uniform down to $\tau_j', \tau_j'' \to 0^+$.
4. **Momentum Regularization $\mathsf{L}(\mathbf{v})$ & Exact Singularity Cancellation Across All $2^N$ Faces (Theorem 2):** Proves time-reversal folding ($\tilde{\boldsymbol{\tau}}' = \tilde{\boldsymbol{\tau}}''$, $\tilde{\mathbf{y}}_j' = \tilde{\mathbf{y}}_j''$), exact cancellation of all $1/\tau_j', 1/\tau_j''$ poles and $\sqrt{\tau_j}$ branch points via $\det[\mathsf{D}\mathsf{H}_{\mathbf{u}}\mathsf{D}] = \det[\mathsf{L}\mathsf{H}_{\mathbf{u}}]$, equality $\lim_{\mathbf{v}\to\tilde{\mathbf{v}}^+}[\mathsf{H}/\mathsf{H}_{\mathbf{u}}] = \nabla_{\mathbf{v}}^2\phi_N(\tilde{\mathbf{v}})$ (including the $N \ge 2$ midpoint-gradient cross-couplings), and exact reductions to $k_{\mathrm{LB}}^{(N)}$, $k_{\mathrm{HB}}^{(N)}$, and every mixed $|I|$-bridge face.
5. **Uniform $\mathcal{O}(\hbar)$ Stationary-Phase / Laplace Reduction in $\mathbf{u}$ (Theorem 3):** Dimensionless scaling $\mathbf{u} - \tilde{\mathbf{u}} = \sqrt{\hbar}\mathsf{D}(\mathbf{v})\mathsf{J}\boldsymbol{\zeta}$ with uniform coercivity $\operatorname{Re}\mathsf{M}(\mathbf{v}) \succeq \mu_0 \mathbb{I}$ and parity cancellation of $\mathcal{O}(\hbar^{1/2})$ terms uniformly down to $\tau_j' = 0^+$.
6. **Uniform $\mathcal{O}(\hbar^{1/2})$ Orthant-Laplace Bound (Lemmas 6.1–6.2 & Theorem 4):** Self-contained polar-coordinate + 1D FKG (Chebyshev association) uniform moment bound and quadratic-scaling lemma valid uniformly over all KKT pairs $(\mathbf{a}, \mathbf{b})$ across every codimension-$k$ corner ($1 \le k \le N$).

## Files

- `proof.md` — Complete self-contained mathematical proof and explicit $N=2$ benchmark model.
- `verify_all.py` — Pure Python/NumPy/SciPy verification script executing all 7 independent numerical and algebraic checks.
- `verification_output.txt` — Verbatim stdout of `python3 verify_all.py`.
- `log.md` — Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted timestamped research trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest verified via `shasum -a 256 -c SHA256SUMS`.

## Reproduction

```bash
python3 verify_all.py
```
Requires only standard Python 3 with `numpy` and `scipy`.
