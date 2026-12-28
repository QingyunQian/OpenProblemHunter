# PC-005761: Stückelberg Lifting of $C_4$ Axions in Large-$h^{1,1}$ F-Theory Compactifications

Complete analytical and computational solution to Physics Commons open problem **PC-005761** (`PC-5761`), posed in *F-theory Axiverse* (`arXiv:2511.20458`) and restated in *A Supernova Constraint on F-theory* (`arXiv:2606.14575`).

## Summary of Main Results

- **Admissible Quantized $G_4$ Fluxes & Exact Charge Matrix:** Derived exact 11D Chern–Simons reduction and 4D Stückelberg charges $\Theta_{\alpha,(iI)} = -\sum_j \mathfrak{C}^I_{ij} (M_{\Sigma_I} f_{jI})_\alpha$ (Cartan) and $\Theta_{\alpha,A} = -\sum_B (M_{b_{AB}} f_B)_\alpha$ (Mordell–Weil), satisfying transversality, Witten/Freed–Witten quantization (with exact spin parity check on smooth toric divisors), D3-brane tadpole cancellation, and exact $D$-term flatness $t_\star \in \ker(\Theta^T) \cap \mathcal{K}_{c_2}$.
- **Exact Stückelberg Vector Masses & $\mathcal{N}=1$ SUSY Saxion Degeneracy:** Proved $M_V^2 = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} G^{-1/2}(\Theta^T K \Theta) G^{-1/2}$ has the exact same nonzero spectrum as the $D$-term saxion mass-squared matrix $M_{\mathrm{sax}}^2$, yielding $M_V \in [3.99 \times 10^8,\, 6.19 \times 10^{12}]\text{ GeV} < m_s$ at $h^{1,1}(B_3) = 500$.
- **Sharp Universal Surviving-Fraction Bounds (Hodge Index + Serre Mod-8 Lattice–Tadpole Theorem):** Proved that per-divisor lifting is bounded both by $\min(\mathrm{rk}(G_I), \rho(\Sigma_I)-1)$ and by the sharp lattice–tadpole cost $\mu_{\min}(G_I, k_I) = \lfloor k_I/2 \rfloor + 1$ for $1 \le k_I \le 7$ ($4$ for $E_8$ at $k_I=8$, $k_I$ for $SU(2), SU(3), G_2, SO(7)$), establishing $f_{\mathrm{surv}} \ge 0.5167$ at the Skeleton endpoint $h^{1,1} = 2249$ ($E_8^{33}\times F_4^{94}\times G_2^{250}\times SU(2)^{375}$) and $f_{\mathrm{surv}} \to 1 - 0.420/1.92 \approx 0.78$ for constructible $D$-flat saturated integer fluxes across genuine Skeleton and Tree ensembles.
- **Mixing with Non-$C_4$ Axions:** Proved the unified Schur-complement projection formula covering both closed-string $C_2$ odd axions (with $B_2$ off-diagonal kinetic mixing, restoring $C_4$ couplings as $f_{C_2} \gg f_{C_4}$) and open-string charged-matter phases (enhancing $g_{a\gamma\gamma}$ and $m_{\mathrm{QCD}}$ by $f_{C_4}/f_r$ in anomaly-paired PQ embeddings when $f_r \ll f_{C_4}$).
- **Visible-Sector Embeddings, Kinetic-Mixing Leakage & Experimental Bounds:** Proved the potential-independent sum rule $\sum_I g_{a\gamma\gamma,I}^2 = \frac{\alpha_{\mathrm{EM}}^2}{M_{\mathrm{pl}}^2} q_{\mathrm{EM}}^T (K^{-1} - \Theta(\Theta^T K \Theta)^+\Theta^T) q_{\mathrm{EM}}$. Complete photon decoupling requires the metric-aligned condition $K^{-1} q_{\mathrm{EM}} \in \operatorname{im}(\Theta)$; direct coordinate-aligned gauging ($\Theta = q_{\mathrm{EM}}$) leaves $\mathcal{R}_{\mathrm{leak}} \in [0.869, 0.997]$ intact via kinetic mixing. Hidden-sector lifting leaves $\mathcal{R} = 1$ while tightening bounds through $D$-flat volume inflation, and anomalous gauging removes the bare QED light threshold $m_{\mathrm{QED}}$, boosting Chandra X-ray couplings by up to $10^{15}\times$.

## Files

- [proof.md](proof.md): Complete self-contained mathematical and physical proof.
- [verify_all.py](verify_all.py): Self-contained Python verification script constructing genuine Skeleton ($h^{1,1}=35\text{–}2249$), Tree ($h^{1,1}=35\text{–}1000$), and analytic benchmark ($h^{1,1}=4$) toric F-theory compactifications.
- [verification_output.txt](verification_output.txt): Exact verified stdout of `verify_all.py` (`ALL VERIFICATION CHECKS PASSED`).
- [log.md](log.md): Concise research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted AI research trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files.

## Reproduction

```bash
python3 verify_all.py
```

Requires only Python 3, `numpy`, and `scipy`.
