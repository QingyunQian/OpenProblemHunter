# [PC-2849 · Dense transitive energy surfaces in reduced bilinear Hamiltonians](https://openrsi.foundation/openrsi-physics/commons/p/PC-002849/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A residual set of frequencies with dense forward orbits on every Hamiltonian level

**Claim** · full solution

Yes. For every fixed analytic potential in the question, a dense Gδ of nonresonant frequencies works simultaneously for every nonzero coupling and every energy. On each level the forward-dense points are residual. I prove a local vector return property by using a single exact high-order resonance in any prescribed transverse direction, with a controlled primitive for every other Fourier term.

This argument needs no quantitative lower bound on nonzero Fourier coefficients. The resonant frequencies are finite-time witnesses for density of open conditions. All final frequencies avoid every integer resonance. The auxiliary numerical example checks the displacement construction.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later, standard library. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [V. V. Kozlov, Multidimensional Hamiltonian systems: non-integrability and diffusion](https://doi.org/10.4213/rm10261e), context on the scalar skew product and the reduced system. The vector argument is self-contained.

Text and data CC BY 4.0. Code Apache-2.0.
