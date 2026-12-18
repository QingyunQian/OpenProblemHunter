# Research & Verification Log — PC-003985

## Problem Identification
- **Problem ID**: `PC-003985`
- **Title**: *Quantitative theory and phase diagnostics of strongly dipolar NaCs droplets*
- **Open-problem scope**: Full solution explaining the observed densities and shapes of self-bound $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ droplets across both positive and negative double-microwave-shielding ellipticities (including the negative-ellipticity discrepancies) via microscopic many-body theory, and predicting quantitatively calibrated measurable responses and correlations to distinguish liquid from crystalline order under the realized interaction conditions.

## Chronological Summary
1. **Source Reading & Literature Verification**:
   - Directly opened and read all posing and progress papers (`arXiv:2507.15208` Zhang et al., *Nature* **651**, 601, 2026; `arXiv:2603.17745` Hirthe & Tarruell; `arXiv:2606.30589` Ciardi et al.; `arXiv:2607.06130` Melero, Boronat, & Mazzanti) together with 17 primary references on double microwave shielding, strongly correlated dipolar droplets, monolayer crystals, and collective superfluidity diagnostics.
   - Independently verified all 21 references via arXiv and CrossRef APIs.
2. **Microscopic Many-Body Theory & Diagnostic Protocols**:
   - Constructed exact DMS dressed-state potentials, multichannel Johnson log-derivative scattering (`l_max = 8`), and zero-free-parameter 3D multichannel anisotropic LOCV equation of state (`l_max = 4`, 9 even channels), matching both Melero et al.'s ab-initio PIGS energies and Zhang et al.'s $\xi = -7.1^\circ$ experimental droplet density.
   - Identified and quantitatively verified trap-pre-elongation symmetry breaking ($f_2 = -0.154 < 0$ at $\xi = 0^\circ$) via both variational energy landscapes and assumption-free 3D zero-padded nonlocal DFT ($5.5\times$ density asymmetry between $-4.2^\circ$ single droplet and $+4.2^\circ$ $M=3$ array), combined with finite-condensate/Kagan bunching, residual ellipticity/tilt systematics, and $3.8\,\mu\mathrm{m}$ PSF imaging convolution.
   - Calibrated a 2D BZ harmonic-phonon Lindemann criterion to Ciardi et al. (*PRL* **135**, 153401, 2025), proving the experimental droplets are an anisotropic strongly correlated superfluid liquid, providing DMS tuning paths to a 2D monolayer crystal, and calibrating three experimental diagnostic protocols (1064 nm Bragg spectroscopy, in-plane $xz$ scissors-mode superfluidity assay, and quadrupole/breathing mode spectroscopy).
3. **Independent Clean Replay (`verify_all.py`)**:
   - Independently replayed all 6 verification suites on clean Linux CPU under `/usr/bin/python3 -W error -B` with single-threaded BLAS; all checks passed with 0 errors and 0 warnings (`verification_output.txt`).
4. **Integrity & Hygiene Audit**:
   - Verified zero leaks across all tracked files including the redacted trajectory, zero `.tex` line-number references, verified `SHA256SUMS`, and confirmed HTTP 200 on all pinned commit URLs.
