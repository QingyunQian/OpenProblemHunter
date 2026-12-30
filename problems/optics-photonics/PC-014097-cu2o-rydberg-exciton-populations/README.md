# PC-014097 · Rydberg-Exciton Populations Formed by Above-Gap Pumping of Cuprous Oxide

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-014097) · Complete resolution (microscopic $(n, l)$ population kinetics + triple no-go for bound-exciton vdW + non-Debye point-charge Stark blockade resolution)

## Summary of Results

We solve both parts of **PC-014097** for bulk $\mathrm{Cu_2O}$ at $T = 1.35\,\mathrm{K}$ pumped at $2.20\,\mathrm{eV}$ ($27.95\,\mathrm{meV}$ above the yellow band gap):

1. **$(n, l)$-Resolved Bound-Exciton Mixture (Theorem 1):** Using exact regular Coulomb continuum wavefunctions $F_{l_k}(\eta, kr)$ and the full 211-state ($n = 1\text{--}20$, all $l$; convergence-checked at $N_{\max} = 24$) Stolz–Schöne–Semkat phonon + IR radiative master equation, we obtain $B_{\mathrm{tot}}(1.35\,\mathrm{K}) = 4.958 \times 10^{-4}\,\mathrm{cm^3\,s^{-1}}$ and uncover a sharp **$l = 2 \to l = 3$ relaxation cliff** (all $l \ge 3$ states are kinematically barred from dipole optical-phonon decay because $|E_b(3D)| = 9.0\,\mathrm{meV} < \hbar\omega_{\Gamma_5^-} = 10.8\,\mathrm{meV}$). In steady state ($\tau_{\mathrm{para}} = 1\,\mu\mathrm{s}$), $1S_{\mathrm{para}}$ holds $99.21\text{--}99.80\%$, $1S_{\mathrm{ortho}}$ holds $0.14\text{--}0.15\%$, and $n \ge 2$ holds $0.65\%$ (zero-field, $\tau_{\mathrm{exc}} = 6.30\,\mathrm{ns}$) or $0.060\%$ (realistic crystal stray-field $l$-mixing matching the $20\,\mathrm{ps}$ plateau of Chakrabarti *et al.* 2025, $\tau_{\mathrm{exc}} = 0.58\,\mathrm{ns}$). Within $n \ge 2$, population is strongly inverted in $n$ ($> 99.5\%$ at $n \ge 6$) and overwhelmingly dark high-$l$ ($96.3\text{--}99.96\%$ at $l \ge 3$; bright $nP \le 1.25\%$).
2. **Negative Answer for Pure Bound-Exciton vdW (Theorem 2):** Bound-exciton interactions **cannot** reproduce the measured $\beta_{\mathrm{exp}}(n) \propto n^{7.038}$ ($\beta(15)/\beta(6) = 493.8$) across $n = 6\text{--}15$:
   - *Convexity ceiling:* Positive mixtures of probe-independent bound states satisfy $\partial\ln\beta_{\mathrm{vdW}}/\partial\ln n \le \max_{n', l'}\partial\ln K_{\mathrm{vdW}}/\partial\ln n \le 5$ ideally ($\le 4.3\text{--}4.8$ with measured $\gamma_{\mathrm{exp}}(n), OD_{\mathrm{exp}}(n)$).
   - *Microscopic cascades & global NNLS bound:* All microscopic cascades give $\beta_{\mathrm{vdW}} \propto n^{3.86\text{--}4.30}$ (ratio $35.2\text{--}51.1$, matching the resonant $n'=16$ control $n^{4.18}$, ratio $49.0$); even unconstrained 211-state global NNLS caps at $\le n^{5.72}$ (ratio $\le 164.6$, RMS $\ge 35.9\%$) across all four tested quantum-defect sets.
   - *Absolute magnitude:* Even at $100\%$ exciton conversion efficiency, $\beta_{\mathrm{vdW}}(15P)$ is $41\times$ to $291\times$ weaker than experiment ($0.284\,\mu\mathrm{W}^{-1}$).
3. **Positive Physical Resolution — Non-Debye Quasi-Static Point-Charge Stark Blockade (Theorems 3 & 4):** Photoexcited carriers diffuse $> 4\,r_O$ during nanosecond LA cooling ($\tau_{\mathrm{cool}}^e = 2.49\,\mathrm{ns}$, $\tau_{\mathrm{cool}}^h = 20.6\,\mathrm{ns}$) into a dilute unbound plasma where $\omega_{\mathrm{Ryd}}/\omega_p \gtrsim 14 \gg 1$ invalidates stationary Debye screening (Amer–Walther–Robicheaux 2026) and $t_{\mathrm{fly}}/\tau_{\mathrm{coh}} = 5.4\text{--}6.3 \gg 1$ enforces quasi-static binary point-charge Stark blockade. Exact non-perturbative multi-shell Stark diagonalization reproduces **with zero free exponents** $\beta_{\mathrm{Stark}}(n) \propto n^{\mathbf{6.902}}$ (ratio **505.6** vs. **493.8**, rel. RMS **17.5%**), the blue-side lineshape root $\Delta E/(\hbar\gamma) = \mathbf{0.467}$ (exp **0.470** over $n=10\text{--}15$), and a self-consistent absolute free-carrier lifetime $\tau_{\mathrm{eh}}^{\mathrm{fit}} = \mathbf{5.59\,\mathrm{ns}}$ (within the linear window $P \ll P_{\mathrm{bim}}$).

## Files

- [`proof.md`](proof.md): Complete theoretical derivation, Theorems 1–4, parameter/population/comparison tables, and verified bibliography.
- [`verify_all.py`](verify_all.py): Self-contained Python (`numpy`, `scipy`) first-principles verification suite reproducing all benchmarks, master-equation solves, $|M|$-resolved $C_6$ + $C_3$ kernels, global NNLS bounds, non-perturbative multi-shell Stark diagonalization, and assertions.
- [`verification_output.txt`](verification_output.txt): Exact saved stdout of `verify_all.py` (`ALL VERIFICATION CHECKS PASSED`, elapsed `203.87s`).
- [`log.md`](log.md): Chronological research, debugging, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver transcript.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksum manifest for all files in this directory.

## Reproduction

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
