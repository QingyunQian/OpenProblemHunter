# Investigation & Verification Log — PC-004095

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all four posing/core FMO 2DES sources (`arXiv:2503.17282`, `PMC9894199` / *PNAS* **119**, e2212630119, 2022, `Sci. Adv.` **6**, eaaz4888, 2020, and `Nat. Chem.` **10**, 780–786, 2018) plus 6 full-text PMC FMO/2DES papers (`PMC5559008`, `PMC1578489`, `PMC3557059`, `PMC1964816`, `PMC9133012`, `PMC6744865`) and verified 6 foundational 2DES/FMO references via CrossRef.
2. **Core Analytical & Microscopic 2DES Resolution (Theorems 1–4):**
   - Proved the exact $\mathrm{SO}(3)$ Binet–Cauchy polarization extinction theorem and derived the exact nonadiabatic vibronic GSB leakage formula explaining naive $\mathbf{P}_{\mathrm{CS}}$ false positives (Theorem 1 & Prop. 1.2).
   - Proved exact KMS / detailed-balance rephasing and non-rephasing beating-map cancellation of all ground-state vibrational beats pointwise in static disorder, with closed-form finite-$\delta\gamma$ $L^2$ error bound (`109,934x` GSB suppression at $77\text{ K}$, `4,084x` at $300\text{ K}$) plus a strictly GSB-free upper-left ESA window (Theorem 2).
   - Derived the static-disorder ensemble ceiling on the 7-site FMO Hamiltonian ($N=10{,}000$ MC), proved the exact vibronic $x$ vs. $x^2$ protection law, and ran full TCL2-Strang non-Markovian vibronic 3D-2DES simulations establishing picosecond vibronic persistence at $77\text{ K}$ ($\tau_{\mathrm{exc}}^{\mathrm{ens}} = 1.33\text{ ps}$) vs. rapid $305\text{ fs}$ damping of resonant $180\text{ cm}^{-1}$ coherence at $300\text{ K}$ (Theorem 3).
   - Certified `0/100` false positives under negative controls, `0.1%` blind lifetime recovery, and exact $5\sigma$ matched-filter SNR & Cramér–Rao bounds (Theorem 4).

## Independent Audit & Replay

- Audited all 16 references against opened arXiv/PMC/Nature/CrossRef records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` across all 5 symbolic and microscopic 3D-2DES suites with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.

## Revision (2026-12-19 — Physics Commons #3099 Needs-Changes)
- Re-scoped claim to a model-level separation protocol (`partial result`) tested on self-generated simulated FMO 2DES spectra (experimental 2DES dataset validation remains open).
- Framed the 77 K persistence verdict as conditional on the BChl 3–4 dimer and bath/vibrational parameters, added Suite 3C sensitivity sweeps in `verify_all.py` (`gamma_vib` in `{0.5, 1.0, 2.0}` ps^-1 and `s` in `{0.02, 0.041, 0.08}` at 77 K across Models A & B), and added a scope comparison against full 7-site non-perturbative simulations (`arXiv:2503.17282`, Ref. [1]).
- Listed exact Hypotheses `(H1)-(H4)` explicitly inside Theorem 2 (index-independent factorized bath lineshape, equal optical dephasing `delta_gamma=0`, transform-limited pulses, Hermiticity-preserving `G_g`) and restricted exact cancellation claims accordingly.
