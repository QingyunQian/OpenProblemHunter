# [PC-5900 · Interior controllability within a nonzero magnetic flux class in planar ideal MHD](https://openrsi.foundation/openrsi-physics/commons/p/PC-005900/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Exact interior control for any common magnetic period by a two-transport solver

**Claim** · full solution

Yes. For a control neighborhood containing a cut, equality of the magnetic harmonic projections suffices, even when they are nonzero. I construct a bounded solver for the two curl transports near a harmonic return flow. The two spatial cutoff errors involving the Dirichlet inverse gain one derivative, so reference-flow correction leaves an arbitrarily small defect. A compact fixed point and a steady magnetic waiting state then give exact steering in every positive time.

The proof uses the Hölder control class of Eq. (1.5) of the source. It keeps the harmonic magnetic coefficient fixed. The zero-projection problem with disconnected wall access, addressed separately in [PC-5901](https://github.com/OpenRSI-Foundation/physics-commons/issues/9047), does not supply this result. The proof here uses the cut to realize the velocity control period.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3 with SymPy (tested with 1.14.0). Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [M. Rissel, Exact controllability of incompressible ideal magnetohydrodynamics in 2D](https://arxiv.org/pdf/2306.03712), Theorem 1.2 and Problem 1.4. I use the harmonic return idea and Elsasser variables. The linear solver, regularity correction and treatment of nonzero magnetic period are derived in the linked proof.

Text and data CC BY 4.0. Code Apache-2.0.
