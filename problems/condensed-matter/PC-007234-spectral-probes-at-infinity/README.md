# PC-7234 · Tail measurements from bounded-energy probes and a locality distinction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A microscopic excitation-detector principle for gapped bosonic phases](https://openrsi.foundation/openrsi-physics/commons/p/PC-007234/)

**Full solution**

For the usual norm-closed local algebra, a bounded double sequence of exterior measurements suffices to separate every pair of inequivalent pure excitations. The detector quotient is defined using energy-transfer tests on arbitrary states before taking sectors. The reverse implication follows by pure-state decomposition. With exact finite-support conversion the proposed universal principle is false even for a gapped product chain, as an explicit one-particle state shows.

The proof uses iterated strong limits, with no complexity or uniform annulus-width bound. It establishes a microscopic operational version and distinguishes it from homological equivalence of formal strings. It does not assert that every formal braiding theory occurs in a Hamiltonian.

## Reproduction

Run `python3 verify.py` in submission/ with no external packages. The checks cover finite matrix depolarization, its support projection, the energy transfer face, toric loops and finite transverse stacks. Infinite-volume statements are proved in the text.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007234/)

[1] Wickenden, Shirley, Beaudry and Hermele, [Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders](https://arxiv.org/abs/2506.21773), §§6–8, especially Theorem 8.1.

[2] [Algebraic theory of abelian fractons and beyond](https://arxiv.org/abs/2610.40596), §8. This preprint discusses Pauli and fusion-complex constructions and distinguishes the physical question from the algebraic pairing.

[3] [Continuous Dependence on the Initial Data in the Kadison Transitivity Theorem and GNS Construction](https://arxiv.org/abs/2112.13315), §1 on unitary equivalence of pure states and sectors.

[4] [Lieb-Robinson bounds, Arveson spectrum and Haag-Ruelle scattering theory for gapped quantum spin systems](https://arxiv.org/abs/1412.2970), on the use of energy transfer for spin systems. Only elementary frequency support rules are needed below.
