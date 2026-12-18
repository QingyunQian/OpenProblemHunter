# Investigation & Verification Log — PC-011081

## Problem
- **ID:** `PC-011081` (`PC-11081`)
- **Title:** Can reciprocal thermal radiation drive an axisymmetric enclosed rotor?
- **Verdict:** **YES** — full analytical proof + exact all-orders 3D Maxwell verification + 50-digit certification + single-material homogeneous corrugated enclosure corollary.

## Timeline (2026-12-18)

1. **Literature Inspection:**
   - Downloaded and inspected source `.tex` files of `arXiv:2608.24967v1` (Shah et al. 2026, Sec. II A–E, Eqs. (5)–(17)), `arXiv:1708.01985v1` (Reid et al. 2017, Sec. III.4 & V.2–V.3), and `arXiv:1207.0374v2` (Krüger–Bimonte–Emig–Kardar, PRB 86, 115423, 2012, Sec. III, V, VII).

2. **Exact Scattering-Matrix & Reciprocity Analysis (Propositions 1 & 2):**
   - Proved all-orders equilibrium/zero-point cancellation ($\mathcal{J}_1^{(1)} + \mathcal{J}_2^{(1)} \equiv 0$) for any axisymmetric rotor $[L_z, S_1] = 0$.
   - Identified that Lorentz reciprocity $S_2^T = P S_2 P$ only constrains $(S_2)_{-n,-m} = (-1)^{m+n}(S_2)_{mn}$ and leaves $|(S_2)_{+1,-1}|^2 - |(S_2)_{-1,+1}|^2$ unconstrained, driving nonzero torque starting at multiple-scattering order $O(T_1^2)$ (thermal self-shadowing) whenever the enclosure breaks all mirror planes containing $\hat{\mathbf{z}}$ and is neither lossless nor perfectly blackbody-absorbing.

3. **Explicit 3D Analytical, All-Orders, 50-Digit, and Single-Material Proofs (Theorems 1–3, Corollary 1):**
   - Constructed the smooth causal isotropic semi-infinite bulk enclosure $\varepsilon_2(\theta,\phi;\omega) = 1 + w_A\chi_A + w_B\chi_B$ ($C_{2h}$ symmetric $\implies$ pure axial torque), derived exact closed-form retarded and quasistatic ($-\frac{576}{25}$) formulas, and proved uniform sign across all $\omega \in (0, \infty)$ for equal dampings $\gamma_A = \gamma_B > 0$, $\omega_{0A} > \omega_{0B} > 0$, yielding $\tau_z^{(1)}(T_1, T_2) \ne 0$ for every $T_1 \ne T_2$.
   - Verified all-orders 3D VSW Riccati ODE against direct 3D Maxwell stress-tensor and Poynting surface integration on two distinct vacuum spheres to 13–14 digits, integrated over the full $300\text{ K} / 600\text{ K}$ spectrum ($\tau_z^{(1)} = -2.106090 \times 10^{-24}\text{ N}\cdot\text{m}$), certified the 3D sheet-coated enclosure to 50 digits with exact `SymPy` Gaunt matrices, and verified purely geometric chirality in a single homogeneous isotropic bulk corrugated enclosure via the Müller–Kress BIE.

4. **Independent Coordinator Audit & Replay:**
   - Verified Proposition 1–2 algebra, causal Lorentz cross-imaginary sign identity, exact arXiv titles from API metadata, and removed local `file://` links from `proof.md`.
   - Independently re-ran `verify_all.py` from scratch (exit code 0), generated `SHA256SUMS`, and passed zero-leak audit with 0 hits.
