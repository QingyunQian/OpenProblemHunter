# Research & Verification Log — PC-013749

**Revision after review.** The original scope statements below are historical. The current claim is partial. The revised §4.4 uses a three-pair deficit valid on each shallow component and hence on their convex hull. This avoids applying clustering to classical mixtures. The arbitrary pure-factor and conventional-order comparison is left open.

## Problem Identification
- **Problem ID**: `PC-013749`
- **Title**: *Intrinsically mixed fracton order produced by local decoherence*
- **Open-problem scope**: Full affirmative resolution—formulating an algebraic theory of mixed-state fracton fusion, mobility, and remote detectors; constructing explicit 3D bosonic local Hamiltonians and finite-depth local decoherence channels producing intrinsically mixed fracton orders hosting transparent fermionic restricted-mobility fractons invisible to every surviving remote detector; and proving complete two-way FDLC non-equivalence against any tensor product of pure 3D gapped ground states, conventional 3D mobile mixed-state topological orders, and decoupled 2D layers.

## Chronological Summary
1. **Source Reading & Literature Verification**:
   - Opened and inspected the posing and progress papers (`arXiv:2610.03864` Kobayashi–Prem–Yu 2026; `arXiv:2506.21773` Wickenden–Shirley–Beaudry–Hermele, *SciPost Phys.* **20**, 106, 2026) along with 16 primary references on fracton self-statistics, fermionic gauge duality, Haah's code, intrinsic mixed-state topological order, and local reversibility.
   - Independently verified all arXiv and CrossRef DOI metadata.
2. **Construction & Exact Proof Architecture**:
   - Formulated dual-framing fermionic gauge decoherence (Theorem 2.2) and instantiated it in Twisted Haah's Code ($\rho_{\mathrm{Haah}}^F$, Type-II fractal IMFO, channel depth $\le 54$) and Fermionic X-Cube ($\rho_{\mathrm{fXC}}$, Type-I foliated IMFO, channel depth $\le 81$).
   - Proved complete remote-detector invisibility ($\Theta_{\mathrm{str}} \equiv 0$, Proposition 4.1) and the three-part two-way FDLC obstruction (Theorem 4.3 via Local Twirling + Uhlmann's theorem; Theorem 4.5 via pullback + self-contained 4-line $\mathbb{F}_4(t)$ No-Strings proof + 2D-slab exactness; Theorem 4.6 via 6-step finite-light-cone windmill breakability + full-Pauli origin-cleaning).
3. **Independent Clean Replay (`verify_all.py`)**:
   - Independently replayed all 6 exact GF(2)/Pauli verification suites on clean Linux CPU under `/usr/bin/python3 -W error -B` with single-threaded BLAS (`1.12 s`, 0 errors, 0 warnings; archived verbatim in `verification_output.txt`), covering tori up to $8\times 8\times 8$ (1024 qubits), all coordinate-plane/tetrahedral windmills, planon T-junctions, full-Pauli origin-cleaning, 2D-slab exactness, and exact Local Twirling commutant bases.
4. **Integrity & Hygiene Audit**:
   - Confirmed zero leaks across all tracked files including the redacted trajectory, zero `.tex` line-number references, verified `SHA256SUMS`, and confirmed HTTP 200 on all pinned repository URLs.

## Scope amendment · 19 December 2026

The original log and trajectory are historical. The unconditional claims concerning conventional reference classes and the old Theorems A and B are withdrawn. The new §4.5 proves an exact two-way obstruction for an arbitrary pure factor with an optional ancillary mixture of uniformly shallow preparations. It uses purity on one subsystem twice, first to transfer generator actions and then to split endpoint purifications. No argument from the name of a mixed topological order to membership in this convex class is used. At 12:42 UTC the six existing suites and an independent finite check of the new lemmas ran on a Linux CPU with warnings treated as errors. Of 384 signed permutation purifications, 32 satisfied both independence tests and all 32 split. This is a selected test record, not a complete development transcript.

A subsequent stability argument uses a group average on the canonical purification to avoid summing termwise errors over an extensive Pauli basis. The remaining large region is compressed by the Schmidt supports of two vectors. This is a proof argument. The finite-instance tests do not supply a quantitative stability constant.
