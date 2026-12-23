# PC-004097: Partial Result — Channel-Resolved Static Detuning and Excitonic Coherence in Photosynthetic Antenna Models

**Claim:** **Channel-resolved and model-dependent partial result** establishing the exact all-orders symmetry selection rule, exact non-perturbative Block Schur-Complement identity, exact weak-coupling $`O(\lambda)`$ Nakajima–Zwanzig asymptotic law and sign-change mechanics, and finite-depth / dimer HEOM evaluations across FMO, LH2 protomers/dimers, PE545 dimer, and PC645 dimers at $`300\text{ K}`$ and $`77\text{ K}`$. Crucially, environment-induced coherence enhances specific large-gap downhill transitions while **suppressing** all six trap-arrival rates ($`-1.4\%`$ to $`-22.1\%`$) and the slowest relaxation rate $`\Lambda_1`$ ($`-40.1\%`$) in full Adolphs–Renger FMO-7 at $`300\text{ K}`$, and suppressing $`\Lambda_1`$ in Kell FMO-7 ($`-44.8\%`$) and A&R FMO-7 at $`77\text{ K}`$ ($`-10.6\%`$). Full 7-site and 8-site FMO runs are finite-depth HEOM benchmarks ($`M=0, N=4\text{–}5`$) reported with explicit depth-truncation uncertainties (`|f(N)-f(N-1)|` up to $`17\text{–}26\%`$ on suppressed FMO-7 channels and $`125\%`$ on FMO-8 `2->1`), while LH2, PE545, and PC645 are analyzed on two-pigment dimers or 3/4-site subunits rather than whole multi-ring complexes.

## Main Theorems & Results

1. **Theorem 1 (All-Orders Multi-Pigment Symmetry Selection Rule & Helmert Bath Reduction):** Proves that any symmetry group $`G`$ commuting simultaneously with $`\hat{H}`$ and $`\hat{\rho}_E`$ forbids coherence between inequivalent 1D irreps to all orders—specializing to $`\Delta\epsilon = 0`$ symmetric dimers ($`\mathbb{Z}_2`$), homogeneous 4-site LH2 B850 rings ($`D_2`$, verified in 4-site HEOM to `5.33e-15 ps^-1`), and $`C_M`$-symmetric rings. Proves exact Helmert bath reduction ($`N \to N-1`$ baths, verified to `3.55e-15 ps^-1`).
2. **Theorem 2 (Exact Non-Perturbative Block Schur-Complement Identity):** Proves to all orders for any $`N`$-pigment antenna that $`K_{\mathcal{R}} = W_{PP}(0)`$ and $`\Delta K^{(\mathrm{coh})} = K_{\mathcal{Q}} - K_{\mathcal{R}} = -W_{PC}(0)[L_{CC} + W_{CC}(0)]^{-1}W_{CP}(0)`$ with $`\sum_\beta \Delta k_{\alpha\to\beta}^{(\mathrm{coh})} = 0`$ (verified in HEOM to `4.08e-15 ps^-1`).
3. **Theorem 3 (Exact Weak-Coupling $`O(\lambda)`$ Nakajima–Zwanzig Asymptotic Law & Sign-Change Mechanics):** Derives the exact leading-order enhancement formula

   ```math
   f_{2\to 1} = \frac{\Delta\epsilon^2}{\Delta E^3}\Big[(1+e^{-\beta\Delta E})(\lambda + s_{\mathrm{even}}(\Delta E)) + (3+e^{-\beta\Delta E})s_{\mathrm{odd}}(\Delta E)\Big] + O(\lambda^2)
   ```

   (matching exact HEOM to ratio `0.99977` for Drude–Lorentz and `0.9951` for UBO, while showing Markovian TCL2 Bloch–Redfield disagrees by $`\sim 25\times`$). Establishes:
   - *Corollary 3a:* Universal weak-coupling Drude–Lorentz enhancement for all $`\Delta\epsilon \neq 0`$ whenever $`k_B T/\gamma > 0.240395`$ (with exact $`T=0`$ reversal root $`\Delta E/\gamma = 0.694971`$).
   - *Corollary 3b:* Red-detuned underdamped vibrational dispersion ($`\Delta E < \Omega_{\mathrm{vib}}`$) drives $`s_{\mathrm{odd}} < 0`$ while blue-detuned ($`\Delta E > \Omega_{\mathrm{vib}}`$) and resonant ($`\Delta E = \Omega_{\mathrm{vib}}`$) regimes enhance transfer.
   - *Corollary 3c:* Proves strict negativity of the $`O(\lambda^3)`$ Zeno coherence-dephasing numerator, explaining small-gap ($`\Delta E \lesssim k_B T`$) and strong-reorganization suppression.
   - *Corollary 3d:* Explicit $`N`$-site spectator-coherence interference law.
4. **Multi-Site and Dimer HEOM Benchmarks Across Natural Antennae (Explicit Model Scope & Truncation Uncertainty):**
   - *Time-Domain Cross-Check:* Direct adaptive BDF ODE integration of $`\int_0^{2\text{ ps}}\mathcal{K}_{2\to 1}^{(X)}(t)\,dt`$ matches Laplace resolvent rates to `5.88e-10` / `7.29e-10`.
   - *Whole FMO-7 and FMO-8 ($`M=0`$, finite depth $`N=4\text{–}5`$ with explicit uncertainty):* Individual large-gap transitions are enhanced (`+6.4%` to `+44.7%`), but in Adolphs–Renger FMO-7 at $`300\text{ K}`$ all six trap-arrival rates (`-1.4%` to `-22.1%`) and $`\Lambda_1`$ (`-40.1%`) are suppressed; $`\Lambda_1`$ is also suppressed in Kell FMO-7 (`-44.8%`) and A&R FMO-7 at $`77\text{ K}`$ (`-10.6%`). Depth differences $`|f(N=5)-f(N=4)|`$ are reported alongside every FMO-7 entry (up to `26.1%` relative on `ex 5->1` and `20.8%` on `ex 2->1`), and 3-site $`77\text{ K}`$ Matsubara check ($`M=0\to 2`$) reveals a `37.3%` low-temperature $`M=0`$ truncation shift.
   - *Small-Subunit LH2 Protomers & 4-Site B850 Ring ($`300\text{ K}`$):* 3-site $`(\alpha,\beta,\text{B800})`$ protomers show strong species divergence (`+13.5%`–`+20.0%` in *Rbl. acidophilus* vs. `-32.4%`–`-141.4%` Zeno suppression in *Mch. purpuratum*).
   - *Two-Pigment Dimer Truncations (converged HEOM, $`300\text{ K}`$ & $`77\text{ K}`$):* FMO dimers (`7/8` enhanced at $`300\text{ K}`$, `8/8` at $`77\text{ K}`$), LH2 B850/B800–B850 dimers, PE545 central dimer (`+5.2%` mean / `+8.5%` disorder avg at $`\lambda_{\mathrm{DL}}=110\text{ cm}^{-1}`$), and PC645 interband dimers (`+24.7%` to `+28.4%` DBV $`\to`$ $`\text{PCB}_{82}`$).

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof and converged HEOM analysis (20 verified opened references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + ODE + multi-site HEOM verification suite (5 suites, `-W error`).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
