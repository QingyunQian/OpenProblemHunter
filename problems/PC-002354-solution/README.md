# [PC-2354 · Look-elsewhere significance of the strange–charm–bottom square-root mass relation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2354)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Finite-family probability of a square-root quark-mass match with error propagation

**Full solution.** For the five-flavor four-decade log-uniform model with PDG 2025 relative errors, the mass-residual scan over distinct ordered triples and r = 2 through 6 gives 1.06389% (95% simulation interval 1.06369–1.06410%). I integrate out the smallest successful target, derive the exact noiseless count integral and the small-tolerance slope, and compare to direct simulation. Updated 2026 inputs give 9.2393%. I quantify scan, precision and prior sensitivity.

See `precision.md` for the sharper calculation. The probability is conditional on the stated search, hierarchy and input conventions. Wilson and empirical Bernstein intervals describe simulation error only. No posterior probability of a physical theory is implied.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2.6 (PCG64). See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing paper, Eq. (10) https://arxiv.org/abs/2606.10060

Quark summaries https://pdg.lbl.gov/2025/tables/rpp2025-sum-quarks.pdf and https://pdg.lbl.gov/2026/tables/rpp2026-sum-quarks.pdf

Cross-section top mass, page 9 https://pdg.lbl.gov/2025/listings/rpp2025-list-t-quark.pdf

Finite-sample error control, Maurer and Pontil, Theorem 4 https://arxiv.org/abs/0907.3740

Text and data CC BY 4.0. Code Apache-2.0.
