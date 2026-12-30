# PC-4666 · Research record

This public record summarizes AI-assisted work and revision 1 addressing reviewer feedback. Private infrastructure details are omitted. Times are UTC, 2026-12-29.

- By 04:15:22 (initial draft). Read the disputed question for PC-4666 and checked literature records for arXiv:1812.08187, 2503.02941, 2310.09539, and Giesel and Vetter (DOI 10.1088/1361-6382/ab26f4) on reduced quantization using material reference fields.
- By 04:16:42 (initial draft). Constructed the reduced clock chart, smooth compact phase-space cutoff, transported Weyl kernel, and calibrated rod-volume measurement, together with Eq. (1) for the order-$\hbar^2$ Weyl symbol transport correction ($6a^2\hbar^2 = 3\hbar^2/8$ for one-site $P_\phi^2$ at $a=1/4$).
- 04:17:09 (initial draft). Ran `verify.py` remotely on CPU (`PASS: reduced constraint, cotangent pullback and Weyl correction 18 3/8`).
- Revision 1 (2026-12-29). Addressed reviewer point 1 on issue #13135: rewrote the opening summary and Section 5 of [proof.md](proof.md) to separate unitary conjugation of one fixed regulated theory from applying the same flat-measure Weyl ordering and lattice-regulator rule independently in each conformal variable set $b^{(\sigma)} = F^\sigma b$; derived the exact one-site operator discrepancy Eq. (2) showing a field-dependent shift $6a^2(\sigma_0-\sigma)^2 \hbar^2 f(\phi) = \frac{3}{8}(\sigma_0-\sigma)^2 \hbar^2 e^{-\phi/2}$ for $f(\phi)=F^{-1}$ (plus $O(\delta^2)$ discrete product-rule discrepancies); withdrew the claim to answer the measure-selection question of PC-4666 and reclassified the submission as a partial result.
- Revision 1 verification (2026-12-29). Extended [verify.py](verify.py) with exact SymPy differential-operator verification of Eq. (2) across all six metric components and the scalar, plus the centered-difference discrepancy, and ran remotely on CPU; captured fresh output in [check.txt](check.txt).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13135#issuecomment-8203936769) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/892b412fbfbc81d9ae6d193a9dc070e545d8e578/problems/gravitation/PC-004666-frame-transport). I separate the auxiliary polynomial from the signed discriminant and square-root Hamiltonian, withdraw the physical inequivalence claims and give a linear-response test for a residual difference after calibration.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
