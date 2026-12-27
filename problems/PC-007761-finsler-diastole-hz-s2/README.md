# PC-007761: Three-Parameter Finsler Diastole Bound for the Hofer–Zehnder Capacity of the Two-Sphere

Complete proof of Physics Commons problem **PC-7761** (`PC-007761`), resolving the open problem raised by Bimmermann and Sohn (`arXiv:2608.20177`, Section 4 Remark; see also `arXiv:2602.12896`).

## Summary of Results

1. **Local system, fixed class, and three-parameter Finsler diastole (`proof.md`, Section 1–2):**
   For any characteristic-$0$ field $\mathbb{K}$ and monodromy $\mu \in \mathbb{K}^\times \setminus \{1, -1\}$ (canonically $\mathbb{K} = \mathbb{C}$, $\mu = e^{2\pi i/3}$ as in Albers–Frauenfelder–Oancea `arXiv:1509.02455`, or $\mathbb{K} = \mathbb{Q}$, $\mu = 2$), let $\mathcal{L}_\mu$ be the $S^1$-equivariant rank-$1$ local system on $\Lambda S^2$ (descending to $\Pi S^2 := \Lambda S^2 / S^1$) with monodromy $\mu$ around $\pi_1(\Lambda S^2) \cong \mathbb{Z}$. Let $\Phi_0 \colon S^2 \times [0, \pi] \to \Pi S^2$ be the smooth three-parameter family of oriented round circles centered at $c \in S^2$ of geodesic radius $\alpha \in [0, \pi]$ (realizing $\Pi^{\le 2\pi}_{g_0} S^2 \simeq M_A(S^2)$, the mapping torus of the antipodal map $A \colon S^2 \to S^2$). Its horizontal lift $\widetilde{\Phi}_0$ satisfies $\partial_{\mathrm{quot}}([\widetilde{\Phi}_0]) = -(\mu + 1)[S^2] \neq 0$, defining the normalized fixed nontrivial relative $3$-class
   $$
   \alpha_3^\mu := -\frac{1}{\mu + 1}[\widetilde{\Phi}_0] \in H_3(\Pi S^2, S^2; \mathcal{L}_\mu) \cong H_3^{S^1}(\Lambda S^2, S^2; \mathcal{L}_\mu)
   $$
   and the three-parameter Finsler diastole
   $$
   \sigma_3^\mu(F) := \inf\Bigl\{ \max_{\gamma \in \mathrm{supp}(c)} \ell_F(\gamma) \;\Big|\; c \in Z_3(\Pi S^2, S^2; \mathcal{L}_\mu),\; [c] = \alpha_3^\mu \Bigr\}
   $$
   together with $\underline{\sigma}_3^\mu(F) := \inf\{ L > 0 \mid [S^2] = 0 \in H_2(\Pi^{< L}_F S^2; \mathcal{L}_\mu) \} \le \sigma_3^\mu(F)$.

2. **General non-reversible Finsler capacity bound (`proof.md`, Section 3):**
   For every smooth, strongly convex (not necessarily reversible) Finsler metric $F$ on $S^2$,
   $$
   c_{\mathrm{HZ}}(D^*_F S^2, d\lambda) \le \underline{\sigma}_3^\mu(F) \le \sigma_3^\mu(F),
   $$
   proved via an explicit smooth convex Fenchel-dual approximation sequence for non-reversible Finsler metrics, the action-filtered $S^1$-equivariant Viterbo isomorphism with local coefficients, and $S^1$-equivariant spectral invariants.

3. **Exact reduction to Bimmermann–Sohn's Theorem 3 (`proof.md`, Section 4):**
   For every smooth positively curved Riemannian metric $g$ on $S^2$,
   $$
   c_{\mathrm{HZ}}(D^*_g S^2, d\lambda) \le \underline{\sigma}_3^\mu(g) \le \sigma_3^\mu(g) \le \sup_{\gamma \in \mathcal{P}_{\mathrm{HZ}}(g)} \ell_g(\gamma),
   $$
   proved via Weyl's isometric embedding, the exact Liouville embedding induced by strictly $1$-Lipschitz closest-point projection into a slightly triaxial ellipsoid $E_\delta$, a $C_{\mathcal{G}}$-subcomplex localization theorem for the stretched $S^1$-equivariant Viterbo transfer map (using BEHWZ compactness and $H_1(\mathbb{R}P^3; \mathbb{Z}_2)$ homology conservation), the characteristic-$0$ action spectral sequence, and bumpy-metric approximation.

4. **Structural dichotomy & sharp tests (`proof.md`, Section 5):**
   Explains why non-equivariant characteristic-$0$ homology fails on the round sphere ($4\pi$ vs $2\pi$), why $\mu = -1$ fails on $M_A(S^2)$, why non-equivariant characteristic-$2$ ($\mathbb{F}_4$) gives $2\pi$ on the round sphere yet cannot algebraically rule out an index-$2$ obstruction, and verifies sharpness on the round sphere, ellipsoids, and non-reversible Katok Randers metrics $F_\alpha$.

## Files

- `proof.md` — Complete mathematical proof.
- `verify_all.py` — Standalone Python/NumPy/SciPy verification script.
- `verification_output.txt` — Captured output of `verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest.
