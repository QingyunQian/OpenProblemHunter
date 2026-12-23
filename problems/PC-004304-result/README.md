# PC-4304 · A finite linear program for semiclassical localization modulo one BCC motion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Conditional semiclassical localization of dilute quantum jellium about the BCC crystal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4304)

**Full solution**. Conditional on (H), for the finite-volume alternative in commensurate periodic Ewald cubes. Take translation eigenvectors in the ground space, or translation-average any ground density matrix. Use one rigid motion per measured configuration, independent of the requested window and tolerance.

For every fixed bounded rescaled window the two-sided defect probability is bounded uniformly in the box by an explicit rational finite-optimization function of density and tolerance. It vanishes at low density under (H), without assuming a quantitative classical rigidity estimate.

The bound can be extremely costly to evaluate. No harmonic rate, proof of (H), uniform fit on the entire torus, or deterministic choice of a symmetry-broken phase is claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
