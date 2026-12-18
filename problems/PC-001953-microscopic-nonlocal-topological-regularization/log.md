# Investigation & Verification Log — PC-001953

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 22 cited references (including Monticone, Mortensen et al., *Opt. Mater. Express* **15**, 1544, 2025 / `arXiv:2503.00519`, Silveirinha, *Phys. Rev. B* **113**, 035103, 2026 / `10.1103/lrh6-7np9`, Serra & Silveirinha, *Rev. Phys.* **13**, 100108, 2025, Prudêncio & Silveirinha, *PRL* **129**, 133903, 2022, Pakniyat–Hassani Gangaraj–Hanson, *PRB* **105**, 035310, 2022, and 17 primary kinetic/topological photonics papers), verifying DOIs and bibliographic details against arXiv and CrossRef.
2. **Partial Analytical & Numerical Resolution (Theorems 1–4 & Conjecture 2.1):**
   - Derived the seven-scale high-$k$ hierarchy for magnetized $n$-InSb, the exact $O(k^2)$ kinetic impedance closure with frequency-dependent Hall viscosity $\nu_{\mathrm{odd}}(\omega)$, and exact Gordeyev/RPA decay $\varepsilon_g(\omega,k) = O(k^{-3}) / O(k^{-4})$.
   - Proved the Schur-Complement Matter–Photon Decomposition isolating $C_{\mathrm{gap},1}[\mathcal{D}_{\mathrm{em}}] = -\operatorname{sgn}(\omega_c)$ across the checked finite-dimensional regularized models (Theorem 1), noting that general infinite-dimensional homotopy/boundary estimates remain open.
   - Proved cubic divergence of finite-$N_{\max}$ Grad/Hermite truncations and showed that while $U(\mathbf{k})$ flattens the uncoupled Vlasov spectrum it leaves nonzero constant interband Berry curvature $+v_{\mathrm{th}}^2/\omega_c^2$ (Theorem 2), presenting $C_{\mathrm{gap},1}^{\mathrm{VB}} = -\operatorname{sgn}(\omega_c)$ as **Conjecture 2.1** alongside direct Green's-function verification of $C_{\mathrm{gap},1}[\mathcal{D}_{\mathrm{em}}^{\mathrm{VB}}] = -1.000000$ and open Gap 2 $C_{\mathrm{gap},2}[\mathcal{D}_{\mathrm{em}}^{\mathrm{VB}}] = +0.999880$.
   - Proved 2D dispersive photonic-crystal quantization on $\mathbb{T}^2$ (Theorem 3), explicit weak-loss line-gap invariance and exact isotropic non-Hermitian EP ring closure of Gap 2 (Theorem 4), and guided edge branch / net chiral propagation sensitivity across PEC and $n$-InSb / Si interfaces under energy-conserving ABCs.

## Independent Audit & Replay

- Audited all 22 references against opened arXiv/CrossRef records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error::SyntaxWarning -B verify_all.py` across all 8 symbolic and numerical verification sections with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
- Second-round consistency tightening: relabeled `-1.000000` / `+0.999880` / `+1.000159` in §§2.4 and 3.1 item 4 strictly as electromagnetic Green's-function invariants $C_{\mathrm{gap}}[\mathcal{D}_{\mathrm{em}}^{\mathrm{VB}}]$ (marking full kinetic invariants as conjectural per Conjecture 2.1), and scoped Theorem 1 and Theorem 2(1) strictly to the computed finite-dimensional models and Hermite truncations $N_{\max}=1\dots 6$ at $\omega_c = +0.6\omega_p^*$ (noting lack of a general large-$k$/large-$|\xi|$ homotopy boundary bound for arbitrary $N_{\max}\ge 1$ and both signs of $\omega_c$).
