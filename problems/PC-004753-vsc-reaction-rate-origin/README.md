# PC-004753 (Partial, Model-Level Result): Microscopic Origin of a Local Reaction-Rate Change Under Collective Vibrational Strong Coupling

**Claim:** **Partial, model-level contribution** (not a full solution of PC-004753). Rather than modeling a specific benchmark ground-state reaction from first principles against its control data, this study analyzes two generic model Hamiltonians—a dipole-gauge Pauli–Fierz double well and the vibrationally-resolved London dispersion model of Ref. [2] (`arXiv:2606.31932` up to $N = 65{,}536$)—and compares a generic planar Fabry–Pérot Purcell bound against published experimental rate ratios. Theorems 1–3 re-derive and synthesize known no-go/dilution results (Li–Nitzan–Subotnik `arXiv:2002.09977`, Campos-Gonzalez-Angulo–Yuen-Zhou `arXiv:2003.06247`, and Du–Poh–Yuen-Zhou `arXiv:2211.05820`) alongside explicit finite-$N$ extensions.

## Main Theorems & Results

1. **Theorem 1 (Re-derivation & Extension of Refs. [11, 12] — Static Energetic No-Go):** Re-deriving the classical static/TST invariance with $H_{\mathrm{DSE}}$ retained from Li, Nitzan & Subotnik (`arXiv:2002.09977`) and the negligible polaritonic TST shift in isotropic cavities from Campos-Gonzalez-Angulo & Yuen-Zhou (`arXiv:2003.06247`), we write the finite-$N$ Matsubara determinant identity (verified to $\le 2.9\times 10^{-12}$) proving $\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ is strictly non-resonant in $\omega_c$ and scales as $O(1/N)$ (`+6.823e-3 / N` at $\Omega_R = 100\text{ cm}^{-1}, T = 300\text{ K}$).
2. **Theorem 2 (Re-derivation of Ref. [15] & Finite-$N$ Overlap Factorization Extension):**
   - *Direct VSC (re-deriving $1/N$ PGH dilution of Du, Poh & Yuen-Zhou `arXiv:2211.05820`):* $\hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(z)$ scales as $\Omega_R^2/N = O(1/N)$, verified directly against 12,000-trajectory $(N+1)$-body BAOAB reactive-flux MD ($1-\kappa_{\mathrm{GH}}/\kappa_{\mathrm{free}} = 0.149/N$), classical PGH energy-diffusion turnover ($1 + 1.256/N$), and full-Hilbert-space Colbert–Miller DVR Lindblad dynamics (`2.974x` at $N=1$ vs. `1.007x` off-resonant control, immediately collapsing to `1.058x` with one resonant spectator).
   - *Cooperative VSC (finite-$N$ extension):* Exact factorization $\hat{\eta}_{\mathrm{coop}}(z) = \alpha_{\mathrm{overlap}}\hat{\eta}_{\mathrm{bright}}(z) + (1-\alpha_{\mathrm{overlap}})\hat{\eta}_{\mathrm{dark}}(z)$ verified in SymPy, MD, and full quantum Lindblad dynamics ($\alpha=1.0 \implies 0.396$, generating purely kinetic Eyring shifts $\Delta\Delta H^\ddagger = -3.51\text{ kJ/mol}, \Delta\Delta S^\ddagger = -19.27\text{ J/(mol}\cdot\text{K)}$; $\alpha=0.5 \implies 0.734$; $\alpha=0.0 \implies 0.996$). Exact finite-$N$ symmetry proves $\mathbb{E}[\alpha_{\mathrm{overlap}}] = 1/N$ under isotropic orientational disorder and $\alpha_{\mathrm{overlap}} \le N_{\mathrm{loc}}/N$ under short-range solvation.
3. **Theorem 3 (3D Multimode Planar Fabry–Pérot Extension of Isotropic-Cavity Scaling [12]):** Exact contour-deformed Sommerfeld dyadic Green's function (verified to `< 5e-4` against exact PEC plates) yields $\Gamma_0(\omega_0) = \frac{2\pi}{N_{\mathrm{eff}}}\frac{\Omega_R^2}{\omega_0}$ with $N_{\mathrm{eff}} = \rho(\lambda_0/n_c)^3$ and universal bounded Purcell factor $F_{P,\parallel}^{\max} = 3$ (independent of $Q$), plus collective dielectric damping inside the polariton band. Comparing the resulting generic Purcell-type bound (whose proportionality to a specific chemical reaction rate is assumed as an order-of-magnitude heuristic rather than derived for a concrete reaction) gives $|\Delta k_{\mathrm{FP}}/k_{\mathrm{bulk}}| \lesssim 10^{-12}\text{--}10^{-10}$ at macroscopic IR VSC ($N_{\mathrm{eff}} \sim 10^{11}\text{--}10^{12}$).
4. **Theorem 4 (Exact Non-Secular Analysis of Model II `arXiv:2606.31932` up to $N = 65{,}536$):** Cross-checked against direct full-Fock-space Lindblad dynamics (`dim=35`, `1225x1225` superoperator). Proves **Diagonal-vs-Coherence Variance Conservation**: while the eigenstate-diagonal variance plateaus at $\sim 0.257\times$, the true quantum variance obeys $\mathrm{Var}_{\mathrm{true}}(\hat{C}_6^{(0)}) = \mathrm{Var}_{\mathrm{eig}} + \mathrm{Var}_{\mathrm{coh}} = 1 + 0.02421/N$ to 4 significant digits (100% of the apparent $O(1)$ suppression moves into off-diagonal dark-state coherences with $\Delta E \sim \sigma/N \ll \gamma_v$). Averaging over `n_real = 40` independent disorder realizations per $N$ up to $N = 65{,}536$ at fixed $\Omega_R = 25.0\text{ cm}^{-1}$ confirms convergence of $N\,\Delta\gamma_A/\gamma_v$ toward the Eq. (31) analytical continuum scale $N_\star$, collapsing the effective 3-state switching rate enhancement strictly as $O(N_\star/N) \to 0$.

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
