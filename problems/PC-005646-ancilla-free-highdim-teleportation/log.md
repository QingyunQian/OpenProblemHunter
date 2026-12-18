# Investigation & Verification Log — PC-005646

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened 10 primary arXiv papers (`2604.06528`, `2411.15437`, `quant-ph/0108108`, `2111.13624`, `2411.09350`, `2412.07353`, `2509.18756`, `2407.10893`, `1609.06094`, `1901.01373`) and verified journal/DOI bibliographic entries via CrossRef.
2. **Scope Assessment (`needs_data: true`):** Verified that `PC-005646` (posed in `arXiv:2604.06528`) calls for an experimental single-photon demonstration in transverse spatial modes, Theorem 2's passive linear-optical scheme reaches only Schmidt number $k = 2$, and the genuine $d$-dimensional ($k=d$) routes of Theorems 4–5 are proposals awaiting laboratory realization. Accordingly, this contribution is framed as a **`partial result`** providing sharp universal converse bounds, exact fidelity and success-probability accounting building on Zhang *et al.* (*Nat. Commun.* 8, 632 (2017), `arXiv:1609.06094`) [12] for the passive 50:50 BS coincidence projection, exact Fock-space simulations, and theoretical optical blueprints across all three ancilla-free regimes.
3. **Theoretical & Numerical Results (Theorems 1–5):**
   - Proved universal heralded measure-and-prepare and Schmidt-number-$k$ fidelity bounds under arbitrary state-dependent postselection (Theorem 1).
   - Constructed an explicit ancilla-free passive linear-optical protocol (single 50:50 BS + two spatial mode sorters) achieving $\overline{F}_{\mathrm{LO}}(d) = \frac{3}{d+1} > \frac{2}{d+1}$ at $p_s = \frac{d-1}{d}$ and deterministic $\overline{F}_{\mathrm{det}}(d) = \frac{3d-1}{d(d+1)} > \frac{2}{d+1}$ for all $d \ge 2$ (Theorem 2).
   - Proved the sharp universal passive linear-optical converse $F_e \le 2/d$, $p_s^{\max}(d) = (d-1)/d$ for all $D \ge d$ (ruling out hyperentanglement bypass), exact purity-dependent unheralded bound and $D=d$ Pareto frontier, and exact higher-$D$ saturation via $(d+D)$-element Equiangular Tight Frames / SIC-POVMs (Theorem 3).
   - Proved exact $F=1$ ancilla-free teleportation via 1-layer and finite-$p_{\mathrm{SFG}}$ cyclic $d$-layer cavity-SFG, derived $F_{\mathrm{non\text{-}post}}^{\mathrm{SFG}}(d,\epsilon) = (1-\epsilon)^{d+1}$, computed realistic InGaP operating tables, and proved exact bulk Laguerre–Gaussian overlap scaling $\gamma^{|\ell|}$ (Theorem 4).
   - Derived exact closed-form success probabilities and lossy-detector depolarizing identity $A_{11}A_0 - A_{01}^2 \equiv B_1^2$ for pre-detection squeezing in all dimensions $d \ge 2$, resolving the open scaling question of `arXiv:2412.07353` (Theorem 5).

## Independent Audit & Replay

- Audited all citations against opened arXiv sources and CrossRef metadata, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py` across all 6 symbolic and bosonic Fock-space verification suites with 0 failures.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) prior to submission.
