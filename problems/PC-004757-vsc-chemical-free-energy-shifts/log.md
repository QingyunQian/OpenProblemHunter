# Investigation & Verification Log — PC-004757

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 8 cited references (`Nat. Commun.` **15**, 2405, 2024; `arXiv:2509.10111`; `Phys. Rev. Lett.` **135**, 263601, 2025 / `arXiv:2509.05156`; `J. Chem. Phys.` **152**, 234107, 2020; `Quantum` **4**, 335, 2020; `Rev. Mod. Phys.` **81**, 1827–1885, 2009; `Phys. Rev. X` **10**, 041027, 2020; `arXiv:2409.08986`), cross-checking all DOIs via CrossRef.
2. **Core Analytical & Numerical Resolution (Theorems 1–6):**
   - Derived the exact single-mode Matsubara reaction free-energy shift, Karamata thermal-cancellation bounds, and resonant Sun & Ribeiro $\mathrm{S_N2}$ 4-mode benchmark (Theorem 1).
   - Proved the exact minimal-coupling classical-EM invariance theorem (**M1**: $\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1,1m}}\equiv 0$, metallic 3D $m=0$ cancellation) and exposed the naive dipole-gauge classicalization artifact via two-$\hbar$ symplectic analysis and anharmonic/double-well exact diagonalization (Theorem 2 & Section 4).
   - Derived the 3D multimode Fabry–Pérot Casimir–Lifshitz–Matsubara free-energy shift, Abel–Plana thermal separation, Green-tensor bridge, Multimode Thermal Reversal ($x_T^{*(\mathrm{FP,ret})} = 8.8607$ vs single-mode $1.6323$, $99.995\%$ thermal cancellation at $300\text{ K}$), and exact sub-wavelength / nanogap regime boundaries exceeding both thermal corrections and chemical uncertainty $\sigma_{\mathrm{rxn}}$ (Theorems 4–6).

## Independent Audit & Replay

- Audited all 8 references verbatim against CrossRef/arXiv records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` from scratch: all `92/92` symbolic and numerical checks passed with zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.

## Revision (2026-12-19 — Physics Commons #3084 Needs-Changes)
- Re-scoped verdict to a model-based partial answer (`partial result`) within equilibrium Pauli–Fierz and continuum Casimir–Lifshitz point-dipole thermodynamics.
- Added explicit Literature Attribution separating established results in Ref. [1] (Sun & Ribeiro 2024) and Ref. [3] (Kotov et al., PRL 2025) from new contributions (unified Matsubara formula, two-hbar gauge diagnostic, Multimode Thermal Reversal, parametric Theorem 6 thresholds).
- Clarified input provenance in Sec. 1.2 (S_N2 polarizabilities back-calculated from assumed collective coupling eta=0.10 at n=0.5 M; 30 A^3 stipulated strong-IR benchmark), expressed Theorem 6 explicitly in |Delta_r alpha_vib(0)|, added validity tags (`g1/w_v > 0.10` and `L < 5 nm` marked outside model range), and added a verified 1–100 A^3 sensitivity sweep in `verify_all.py` §6.5 (`101/101` checks pass).
