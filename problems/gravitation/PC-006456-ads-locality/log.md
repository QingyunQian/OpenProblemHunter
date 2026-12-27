# Work log for PC-6456

I optimized the separation on a great semicircle in the optical metric. Inserting the code projection in both orders of the physical commutator gives a product of leakage bounds. Extrapolation at Chebyshev nodes turns early-time suppression into a spectral-width requirement.

Run `python3 verify.py`. Tests cover 400 cap pairs and 132 extrapolation and remainder checks. These validate finite formulas, with the continuum and scale-dependent implications proved in the manuscript.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
