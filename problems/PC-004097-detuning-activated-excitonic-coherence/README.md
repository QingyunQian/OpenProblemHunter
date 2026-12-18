# PC-004097: Does Static Detuning Activate Transfer-Enhancing Excitonic Coherence in Light-Harvesting Antennae?

**Claim:** **Full solution (YES — conditionally and selectively)** establishing the exact all-orders symmetry selection rule, exact non-perturbative Block Schur-Complement identity, exact weak-coupling $O(\lambda)$ Nakajima–Zwanzig asymptotic law and sign-change mechanics (showing why Markovian TCL2 Bloch–Redfield fails by $\sim 25\times$), and converged numerically exact multi-site Hierarchical Equations of Motion (HEOM, up to Hilbert–Liouville dimension `89,180`) across four real natural photosynthetic antennae (FMO, LH2, PE545, and PC645) at $300\text{ K}$ and $77\text{ K}$.

## Main Theorems & Results

1. **Theorem 1 (All-Orders Multi-Pigment Symmetry Selection Rule & Helmert Bath Reduction):** Proves that any symmetry group $G$ commuting simultaneously with $\hat{H}$ and $\hat{\rho}_E$ forbids coherence between inequivalent 1D irreps to all orders—specializing to $\Delta\epsilon = 0$ symmetric dimers ($\mathbb{Z}_2$), homogeneous 4-site LH2 B850 rings ($D_2$, verified in 4-site HEOM to `5.33e-15 ps^-1`), and $C_M$-symmetric rings. Proves exact Helmert bath reduction ($N \to N-1$ baths, verified to `3.55e-15 ps^-1`).
2. **Theorem 2 (Exact Non-Perturbative Block Schur-Complement Identity):** Proves to all orders for any $N$-pigment antenna that $K_{\mathcal{R}} = W_{PP}(0)$ and $\Delta K^{(\mathrm{coh})} = K_{\mathcal{Q}} - K_{\mathcal{R}} = -W_{PC}(0)[L_{CC} + W_{CC}(0)]^{-1}W_{CP}(0)$ with $\sum_\beta \Delta k_{\alpha\to\beta}^{(\mathrm{coh})} = 0$ (verified in HEOM to `4.08e-15 ps^-1`).
3. **Theorem 3 (Exact Weak-Coupling $O(\lambda)$ Nakajima–Zwanzig Asymptotic Law & Sign-Change Mechanics):** Derives the exact leading-order enhancement formula
   $$f_{2\to 1} = \frac{\Delta\epsilon^2}{\Delta E^3}\Big[(1+e^{-\beta\Delta E})(\lambda + s_{\mathrm{even}}(\Delta E)) + (3+e^{-\beta\Delta E})s_{\mathrm{odd}}(\Delta E)\Big] + O(\lambda^2)$$
   (matching exact HEOM to ratio `0.99977` for Drude–Lorentz and `0.9951` for UBO, while showing Markovian TCL2 Bloch–Redfield disagrees by $\sim 25\times$). Establishes:
   - *Corollary 3a:* Universal weak-coupling Drude–Lorentz enhancement for all $\Delta\epsilon \neq 0$ whenever $k_B T/\gamma > 0.240395$ (with exact $T=0$ reversal root $\Delta E/\gamma = 0.694971$).
   - *Corollary 3b:* Red-detuned underdamped vibrational dispersion ($\Delta E < \Omega_{\mathrm{vib}}$) drives $s_{\mathrm{odd}} < 0$ while blue-detuned ($\Delta E > \Omega_{\mathrm{vib}}$) and resonant ($\Delta E = \Omega_{\mathrm{vib}}$) regimes enhance transfer.
   - *Corollary 3c:* Proves strict negativity of the $O(\lambda^3)$ Zeno coherence-dephasing numerator, explaining small-gap ($\Delta E \lesssim k_B T$) and strong-reorganization suppression.
   - *Corollary 3d:* Explicit $N$-site spectator-coherence interference law.
4. **Converged Numerically Exact Multi-Site HEOM Benchmarks Across Natural Antennae:**
   - *Time-Domain Cross-Check:* Direct adaptive BDF ODE integration of $\int_0^{2\text{ ps}}\mathcal{K}_{2\to 1}^{(X)}(t)\,dt$ matches Laplace resolvent rates to `5.88e-10` / `7.29e-10`.
   - *FMO (*C. tepidum*, $300\text{ K}$ & $77\text{ K}$):* 7/8 dimers enhanced at $300\text{ K}$ (`+0.75%` to `+20.4%`), 4/4 primary dimers enhanced under Gaussian static disorder ($\sigma = 60\text{ cm}^{-1}$), 8/8 enhanced at $77\text{ K}$ (`+3.4%` to `+11.6%`). Full 7-site (dim `22,638`, cross-checked at `45,276` & `89,180`) and 8-site (dim `21,120`) HEOM demonstrate selective funnel steering: dominant large-gap downhill steps ($\Delta E \gtrsim 145\text{ cm}^{-1}$) are enhanced (`+6.4%` to `+44.7%`), while small-gap lateral steps and near-degenerate spectator channels are suppressed.
   - *LH2 (*Rbl. acidophilus* vs marine *Mch. purpuratum*, $300\text{ K}$):* 100% of B850 $\alpha\beta$-dimer static-disorder realizations are enhanced in both species; B800 $\to$ B850 shows dramatic species divergence—strongly enhanced in *Rbl. acidophilus* (`+13.5%`–`+20.0%` protomer; `+25.8%`–`+29.2%` disorder ensemble, $P \ge 0.995$) vs. strongly suppressed in *Mch. purpuratum* (`-32.4%` to `-141.4%` protomer; `-106%` to `-229%` disorder ensemble).
   - *Cryptophyte PE545 & PC645 ($300\text{ K}$):* PE545 transitions from red-detuned vibrational suppression at weak background $\lambda_{\mathrm{DL}}$ to net enhancement (`+5.2%` mean, `+8.5%` disorder avg, $P=0.999$) at full solvent $\lambda_{\mathrm{DL}}=110\text{ cm}^{-1}$; PC645 DBV $\to$ $\text{PCB}_{82}$ is strongly enhanced (`+24.7%` to `+28.4%`) while smaller-gap DBV $\to$ MBV is Zeno-suppressed.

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
