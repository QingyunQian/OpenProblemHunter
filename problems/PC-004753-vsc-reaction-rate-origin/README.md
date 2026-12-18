# PC-004753: Microscopic Origin of a Local Reaction-Rate Change Under Collective Vibrational Strong Coupling

**Claim:** **Full solution** establishing from first principles the exact energetic vs. dynamical decomposition, finite-$N$ collective scaling, full 3D multimode Fabry–Pérot electrodynamics, and exact non-secular resolution of collective London-dispersion catalysis (`arXiv:2606.31932` up to $N = 65{,}536$) for unpumped ground-state chemical reactions under collective vibrational strong coupling (VSC).

## Main Theorems & Results

1. **Theorem 1 (Static Energetic No-Go — Classical Exact Invariance & Quantum $O(1/N)$ Bound):** Retaining the exact dipole self-energy $H_{\mathrm{DSE}}$, classical TST gives $\Delta\Delta F^\ddagger_{\mathrm{cl}} \equiv 0$ identically for arbitrary $N, M, \omega_\alpha, \Omega_R, T$ (whereas omitting $H_{\mathrm{DSE}}$ introduces a spurious $-D^2/2$ static shift). Quantum Matsubara TST obeys an exact Schur-complement determinant identity (verified to $\le 2.9\times 10^{-12}$) proving $\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ is strictly non-resonant in $\omega_c$ and scales as $O(1/N)$ (`+6.823e-3 / N` at $\Omega_R = 100\text{ cm}^{-1}, T = 300\text{ K}$).
2. **Theorem 2 (Exact Collective Schur-Complement Effective Bath & Overlap Factorization Theorem):**
   - *Direct VSC:* $\hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(z)$ scales as $\Omega_R^2/N = O(1/N)$, verified directly against 12,000-trajectory $(N+1)$-body BAOAB reactive-flux MD ($1-\kappa_{\mathrm{GH}}/\kappa_{\mathrm{free}} = 0.149/N$), classical PGH energy-diffusion turnover ($1 + 1.256/N$), and full-Hilbert-space Colbert–Miller DVR Lindblad dynamics (`2.974x` at $N=1$ vs. `1.007x` off-resonant control, immediately collapsing to `1.058x` with one resonant spectator).
   - *Cooperative VSC:* Exact factorization $\hat{\eta}_{\mathrm{coop}}(z) = \alpha_{\mathrm{overlap}}\hat{\eta}_{\mathrm{bright}}(z) + (1-\alpha_{\mathrm{overlap}})\hat{\eta}_{\mathrm{dark}}(z)$ verified in SymPy, MD, and full quantum Lindblad dynamics ($\alpha=1.0 \implies 0.396$, generating purely kinetic Eyring shifts $\Delta\Delta H^\ddagger = -3.51\text{ kJ/mol}, \Delta\Delta S^\ddagger = -19.27\text{ J/(mol}\cdot\text{K)}$; $\alpha=0.5 \implies 0.734$; $\alpha=0.0 \implies 0.996$). Exact finite-$N$ symmetry proves $\mathbb{E}[\alpha_{\mathrm{overlap}}] = 1/N$ under isotropic orientational disorder and $\alpha_{\mathrm{overlap}} \le N_{\mathrm{loc}}/N$ under short-range solvation.
3. **Theorem 3 (Full 3D Multimode Planar Fabry–Pérot Electrodynamics & Intensive $1/N_{\mathrm{eff}}$ Bound):** Exact contour-deformed Sommerfeld dyadic Green's function (verified to `< 5e-4` against exact PEC plates) yields $\Gamma_0(\omega_0) = \frac{2\pi}{N_{\mathrm{eff}}}\frac{\Omega_R^2}{\omega_0}$ with $N_{\mathrm{eff}} = \rho(\lambda_0/n_c)^3$ and universal bounded Purcell factor $F_{P,\parallel}^{\max} = 3$ (independent of $Q$). At macroscopic IR VSC ($N_{\mathrm{eff}} \sim 10^{11}\text{--}10^{12}$), $|\Delta k_{\mathrm{FP}}/k_{\mathrm{bulk}}| \lesssim 10^{-12}\text{--}10^{-10}$ (matching null replications), whereas sub-wavelength nanocavities ($V_{\mathrm{eff}} \sim 10\text{--}30\text{ nm}^3$) yield genuine $O(1)$ resonant rate changes.
4. **Theorem 4 (Exact Non-Secular Resolution of Collective London-Dispersion Catalysis `arXiv:2606.31932` up to $N = 65{,}536$):** Cross-checked against direct full-Fock-space Lindblad dynamics (`dim=35`, `1225x1225` superoperator). Proves **Diagonal-vs-Coherence Variance Conservation**: while the eigenstate-diagonal variance plateaus at $\sim 0.257\times$, the true quantum variance obeys $\mathrm{Var}_{\mathrm{true}}(\hat{C}_6^{(0)}) = \mathrm{Var}_{\mathrm{eig}} + \mathrm{Var}_{\mathrm{coh}} = 1 + 0.02421/N$ to 4 significant digits (100% of the apparent $O(1)$ suppression moves into off-diagonal dark-state coherences with $\Delta E \sim \sigma/N \ll \gamma_v$). Exact non-secular $(N+1)$-mode dynamics up to $N = 65{,}536$ at fixed $\Omega_R = 25.0\text{ cm}^{-1}$ proves $\Delta\gamma_A/\gamma_v \to N_\star/N$ ($N_\star \approx 350$), collapsing the per-reactant enhancement strictly as $O(N_\star/N) \to 0$ (`1.00043` at $N=65{,}536$).

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof (27 verified opened references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` 7-part verification suite (`-W error`).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
