# [PC-4492 · Microscopic driven-Gross-Pitaevskii theory of lattice-phase elasticity and superfluid response in parametrically driven condensates](https://openrsi.foundation/openrsi-physics/commons/p/PC-004492/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Periodic Gross–Pitaevskii cells distinguish stripe elasticity from finite-time sound softening

**Claim** · full solution

I derive the coupled phase and displacement response from a periodic GPE cell, including density–strain mixing and a relative-twist derivative, and check it by direct Bloch propagation. At three reported drive and contrast pairs, a short-window extraction on one lock gives apparent layer parameters 3.66, 3.37 and 2.40 in squared micrometres per squared ms. The corresponding relaxed modulus increases. The exact long-wavelength poles on the two standing locks tested do not give simultaneous agreement with the measured sound speeds and 94% fraction.

A bulk derivation and quantitative test of the two temporal locks, with an explicit negative result for stable hydrodynamic interpretation. The fit trend is sensitive to observation time and lock. One reference scale uses the transverse slope and a second uses the nominal chemical potential. Neither calculation is a reconstruction of a particular finite trapped initial condition.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Liebster et al., Eq. (2), Fig. 4 and Methods](https://arxiv.org/abs/2503.10519) for the experiment, GPE and extraction target, [Hofmann and Zwerger](https://arxiv.org/abs/2012.06569) on superfluid smectics, and [Blakie et al.](https://arxiv.org/abs/2306.04794) on equilibrium sound.

Text and data CC BY 4.0. Code Apache-2.0.
