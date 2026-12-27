# PC-009358: Matching the Equal-Mass Sunrise Coactions at $D = 2$

- **Problem ID:** `PC-009358` (`PC-9358`)
- **Domain:** High-Energy Theory / Mathematical Physics (Feynman Integrals & Motivic Coactions)
- **Status:** Complete Analytic Proof + Independent Symbolic & 45-Digit Numerical Verification
- **Author:** Qingyun Qian (`QingyunQian`), The Hong Kong University of Science and Technology (Guangzhou)

## Summary of Resolution

We establish the exact relationship between the finite two-dimensional sunrise coaction extracted from the $D = 2 - 2\varepsilon$ equivariant-gauge construction of Claasen et al. (`arXiv:2611.26679`) and Tapušković's strict $D = 2$ motivic Galois coaction (*Commun. Number Theory Phys.* **18**(2), 261–326, 2024; `arXiv:2303.17534`):

1. **Exact Convention Dictionary & 2-Isogeny:** Tapušković's Feynman-parameter elliptic curve $\mathcal{E}_{\mathrm{FP}}$ and the maximal-cut elliptic curve $E_{\mathrm{MC}}$ satisfy $\Phi_2(j_{\mathrm{FP}}(x), j_{\mathrm{MC}}(x)) \equiv 0$ identically in $\mathbb{Q}(x)$ with $\tau_{\mathrm{FP}} = 2\tau_{\mathrm{MC}}$ and $\Lambda_{\mathrm{FP}} = \mathbb{Z}\psi_1 \oplus \mathbb{Z}(2\psi_2) \subset \Lambda_{\mathrm{MC}}$. The rational 2-isogeny cancels identically from the de Rham coaction and single-valued period matrix.
2. **Exact Pro-Unipotent Agreement (Zero Regulator Anomaly):** Once the canonical sunrise basis carries the motivically weight-0 normalization $2\pi i/\psi_1$ (required for $\overline{\mathbf{Q}(-\varepsilon)} = \mathbf{Q}(\varepsilon)$, non-vanishing Bloch–Wigner Clausen constant $2i\,\mathrm{Cl}_2(\pi/3)$, and exact $\Gamma_1(6)$-equivariance of $\mathbf{P}^{\mathrm{sv}}$), all $\varepsilon$-poles and all $O(\varepsilon)$ maximal-cut and mass-scaling deformations ($f_2, f_4, \log 3, \zeta_3, \log(m^2/\mu^2)$) drop out under $\mathbf{D}(\varepsilon) = \operatorname{diag}(4, (2\pi i\varepsilon)^2, 2\pi i\varepsilon)$:
   $$\lim_{\varepsilon\to 0}\mathbf{D}(\varepsilon)^{-1}\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)\mathbf{D}(\varepsilon) = \begin{pmatrix} 1 & 0 & 0 \\ u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}} & 1 & 0 \\ u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}} & 0 & 1 \end{pmatrix},$$
   agreeing identically with the unipotent left factor $\mathcal{P}_E^{\mathrm{u},\mathrm{left}}$ of Tapušković's period matrix $\mathcal{P}_E = \mathcal{P}_E^{\mathrm{u},\mathrm{left}}\mathcal{P}_E^{\mathrm{ss}}$ (and with $\mathcal{O}(U_\tau^{\mathrm{dR}})$ in the relative completion of $\Gamma_1(6)$).
3. **Exact Discrepancies & Master Conjugation Identity:** Compared to Tapušković's full strict $D = 2$ coaction $\Delta_{\mathrm{Tap}}^{\mathrm{full}}(I_G^{\mathfrak{m}}) = I_G^{\mathfrak{m}}\otimes K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G_{s(e_1)}}^{\mathfrak{m}}\otimes K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G\setminus e_3}^{\mathfrak{m}}\otimes I_{G,G\setminus e_3}^{\mathfrak{dr}}$, Claasen et al.'s limit differs in two exact structural respects: (i) truncation of the reductive $\mathrm{GL}_2$ factor ($K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} \mapsto 1$, $K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} \mapsto 0$), and (ii) equivariant-gauge vs. algebraic de Rham unipotent frame (conjugation by $\mathcal{P}_E^{\mathrm{ss}} = \operatorname{diag}(P_{\mathrm{ell}}, 1)$, which moves $2\pi i\,\omega_a$ between the right and left tensor slots, trading $\Gamma_1(6)$-invariance for $\Gamma_1(6)$-equivariance and restoring $\Delta\circ\partial_\tau = (\mathrm{id}\otimes\partial_\tau)\circ\Delta$). Both matrices are bridged identically by
   $$\mathcal{P}_E^{\mathrm{sv}}(\tau) = \big(\overline{\mathcal{P}_E^{\mathrm{ss}}(\tau)}\big)^{-1}\,\mathbf{U}_{\mathrm{Cl}}^{\mathrm{sv},(0)}(\tau)\,\mathcal{P}_E^{\mathrm{ss}}(\tau).$$

## Files

- `proof.md` — Complete self-contained mathematical proof and structural theorem.
- `verify_all.py` — Independent Python (`SymPy` + 45-digit `mpmath`) verification suite covering all 8 symbolic, modular, Baikov-cut, and numerical checks.
- `verification_output.txt` — Verbatim stdout of `python3 verify_all.py` (all 8 suites passing).
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted reasoning and tool-use trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all files in this directory.

## Reproduction

```bash
python3 verify_all.py
```
Requires Python 3 with `sympy` and `mpmath`.
