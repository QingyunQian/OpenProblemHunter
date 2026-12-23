# PC-004574: Unstable-Periodic-Orbit Scarring of Thermal Eigenstates in an Interacting Fermion Lattice Model

Complete affirmative resolution of Physics Commons problem **PC-004574**, exhibiting a nonintegrable, genuinely interacting two-leg spinless fermion ladder family at fixed half-filling $\nu = 1/2$ with exact symplectic Grassmannian TDHF unstable periodic orbits (both filled-band TI and delocalized metallic Fermi-sea) inside a chaotic TDHF phase-space region, and establishing statistically significant symmetry-resolved UPO scarring (vs $`N_{\mathrm{typ}}=100`$ typical Slater determinants, $`N_{\mathrm{rung}}=200`$ rung-product controls, smooth-LDOS-matched nulls, and 32-state control nulls across `mid-20%`, `mid-50%`, and *a priori* Heller-period windows) coexisting with volume-law entanglement entropy and microcanonical ETH across $M = 12, 14, 16, 18$ sites.

## Contents

- [proof.md](proof.md): Complete analytical proofs of Theorem 1 (exact Bloch-diagonal invariant UPO spheres $`S^2 \subset \mathrm{Gr}(R, 2R)`$), Theorem 2 (exact $`Q`$-block symplectic monodromy decomposition), symmetry-projection normalization and GOE–GUE reality factor, enlarged control tests (SDs, bootstrap CIs, $`z`$-scores, $`p`$-values), LDOS-matched and 32-state control nulls, multi-window comparison (`mid-20%`, `mid-50%`, Heller period), volume-law EE, and ETH analysis.
- [verify_all.py](verify_all.py): Standalone deterministic Python/NumPy/SciPy verification script reproducing Parts 1–6 (exact UPO invariance, $`Q`$-block vs full $72\times 72$ monodromy cross-check, Benettin chaotic Lyapunov exponents, symmetry-resolved ED across $R = 6, 7, 8, 9$ with $`N_{\mathrm{typ}}=100`$ and $`N_{\mathrm{rung}}=200`$ controls, LDOS-matched and 32-state nulls, all 3 windows, volume-law EE & 4-observable ETH, free-fermion negative controls, and independent metallic Fermi-sea UPO confirmation at $`R = 8`$).
- [verification_output.txt](verification_output.txt): Unedited stdout from `python3 -I -W error verify_all.py` (exit code 0, ~161s).
- [log.md](log.md): Research, debugging, and verification log.
- [sources.md](sources.md): Verified bibliography of all directly opened and inspected arXiv sources.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted solving trajectory with timestamps preserved.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity manifest for all tracked deliverables.

## Reproducing Verification

```bash
python3 -I -W error verify_all.py
```
