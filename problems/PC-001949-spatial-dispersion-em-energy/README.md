# PC-001949: Macroscopic Electromagnetic Energy Density in Metamaterials and Metasurfaces with Strong Spatial Dispersion

**Claim:** **Full solution** establishing a complete, gauge-covariant, real-space macroscopic energy and power-flux balance for passive linear strongly spatially dispersive bulk metamaterials and 2D metasurfaces with arbitrary boundaries, arbitrary multi-branch/evanescent/transient superpositions, explicit termination/interface energy classification, rigorous microscopic-to-macroscopic equivalence, and exact bulk-mode and weak-spatial-dispersion Brillouin limit reductions.

## Main Theorems

1. **Definition 1.1, Proposition 1.2 & Theorem 1.3 (Homogenization Convention, Gauge Covariance, & Field-Only No-Go):** Specifies the unit-cell spatial-filtering homogenization convention, proves exact Maxwell gauge covariance between Landau–Lifshitz and Casimir/bianisotropic gauges, proves a No-Go theorem showing no local functional of $(\mathbf{E},\mathbf{H})$ and their time derivatives alone can yield positive macroscopic energy matching microscopic averages (nodal-plane counterexample with $\mathbf{E}=\mathbf{H}\equiv 0$ everywhere on a plane yet $u_{\mathrm{micro}}>0$), and proves naive Brillouin/Agranovich–Ginzburg formulas turn strictly negative (`-2.5503 < 0` vs. true `+4.8462 > 0`) on off-shell evanescent modes.
2. **Theorems 2.2–2.3 (Real-Space Bulk Port-Hamiltonian Balance & Complete Passive Boundary/Interface Energy Classification):** Derives $\partial_t u_{\mathrm{bulk}} + \nabla\cdot(\mathbf{S}_{\mathrm{EM}} + \mathbf{S}_{\mathrm{SD}}) = -p_{\mathrm{diss}} + p_{\mathrm{ext}} \to p_{\mathrm{ext}}$ with strictly positive-definite $u_{\mathrm{bulk}} = \frac{1}{2}\Psi^{\mathsf{T}}\mathsf{M}\Psi \ge 0$, classifies all passive terminations (memoryless Lagrangian ABCs with $u_\Gamma=0$, reactive dynamic boundary ports / wire-end patch capacitances with $u_\Gamma \ge 0$, covariant Robin ABC in nonlocal polar crystals with $\gamma_R \ge 0$ and exact $u_\Gamma \ge 0$, and signed $O(a)$ Gibbs dividing-surface excess energy $\Delta u_\Gamma$ for asymmetric cuts), and proves exact global conservation against exterior vacuum Poynting flux $\hat{\mathbf{n}}\cdot(\mathbf{E}^+\times\mathbf{H}^+)$.
3. **Theorems 3.1–3.3 (Real-Space Energy Balance for Strongly Spatially Dispersive 2D Metasurfaces):** Derives exact 2D nonlocal GSTC energy balance $\partial_t u_s + \nabla_\parallel\cdot\mathbf{S}_s = -\hat{\mathbf{n}}\cdot(\mathbf{S}_{\mathrm{EM}}^+ - \mathbf{S}_{\mathrm{EM}}^-) - p_{s,\mathrm{diss}}$ with strictly positive $u_s \ge 0$, explicit normal-dipole surface flux $\mathbf{S}_{s,\mathrm{norm}}$, passive 1D edge terminations $u_{\mathrm{edge}} \ge 0$, 2D surface Schur-complement AG identities, and the Guided Surface-Polariton Group-Velocity Theorem.
4. **Theorems 4.1–4.2 (Two-Spectral-Point Complex-$\mathbf{k}$ Congruence & Real-Space Boundary-Port Foster Theorem):** Proves the exact two-spectral-point complex-$\mathbf{k}$ bilinear congruence (resolving the open two-spectral-point problem noted in `arXiv:2611.07243`, Sec. V.B), yielding normal-flux orthogonality, evanescent tunneling cross-flux, and the exact Real-Space Boundary-Port Foster Theorem equating total bulk + interface (or sheet + edge) energy strictly to exterior vacuum boundary fields and their $\omega$-derivatives.
5. **Theorem 5.1 & Section 5.2 (Microscopic-to-Macroscopic Equivalence):** Proves exact scattering-matrix / Wigner–Smith equivalence (with exact oblique impedance-dispersion correction) and demonstrates microscopic equivalence across hydrodynamic slabs, loaded wire media, 6-wave exciton-polariton slabs, full-wave $2N$-layer stratified multilayers (upgrading asymmetric cuts from $O(a)$ to $O(a^2)$ by 131x with interface-excess sheets), and finite $N$-cell discrete nonlocal lattices and $N$-meta-atom strips ($O((ka)^2)$ convergence).
6. **Theorems 6.1–6.2 (Exact Limiting Reductions):** Proves exact recovery of bulk-mode AG formulas, $\langle\mathbf{S}_{\mathrm{EM}}+\mathbf{S}_{\mathrm{SD}}\rangle = \mathbf{v}_g\langle u_{\mathrm{bulk}}\rangle$, uniaxial wire-medium results, full 3D gauge reduction of $O(k), O(k^2)$ weak spatial dispersion to bianisotropic Brillouin/Serdyukov formulas, and the quasi-monochromatic Brillouin/AG envelope limit to $O((\Delta k)^2)$.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof (Sections 1–8, 13 verified opened references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` verification suite (9 test suites).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output (`ALL 9 INDEPENDENT VERIFICATION SUITES PASSED (0 failures)`).
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
