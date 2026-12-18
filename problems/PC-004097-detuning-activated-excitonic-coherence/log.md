# Investigation & Verification Log — PC-004097

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 20 cited references—including all three posing sources (`arXiv:2606.13404`, `PMC13167767` / *PNAS* **123**, e2531363123, 2026, and *Chem. Soc. Rev.* **55**, 1089–1130, 2026) and 17 primary open-quantum-system, HEOM, and natural-antenna spectroscopy/parameter papers—verifying metadata via arXiv, PMC, and CrossRef.
2. **Analytical Proofs (Theorems 1–3 & Corollaries 3a–3d):**
   - Proved the all-orders multi-pigment symmetry selection rule and exact Helmert bath reduction (Theorem 1).
   - Proved the exact non-perturbative Block Schur-Complement Identity separating coherence-mediated rate modifications from the coherence-omitted reference kernel (Theorem 2).
   - Derived the exact $O(\lambda)$ Nakajima–Zwanzig asymptotic law explaining Markovian TCL2 failure, exact Drude–Lorentz enhancement threshold $k_B T/\gamma > 0.240395$, $T=0$ sign-reversal root $\Delta E/\gamma = 0.694971$, vibrational resonance sign inversion, strict $O(\lambda^3)$ Zeno dephasing negativity, and $N$-site spectator interference (Theorem 3).
3. **Converged Numerically Exact Multi-Site HEOM Verification (Suites 1–5):** Verified exact time-domain vs Laplace resolvent equivalence (`5.88e-10`) and computed full-antenna and static-disorder-averaged coherence enhancements across FMO (dimers + full 7-site up to dim `89,180` + full 8-site dim `21,120`), LH2 (*Rbl. acidophilus* vs *Mch. purpuratum*), PE545, and PC645 at $300\text{ K}$ and $77\text{ K}$.

## Independent Audit & Replay

- Audited all 20 references verbatim against arXiv/PMC/CrossRef records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` across all 5 symbolic, time-domain ODE, and multi-site HEOM suites with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
