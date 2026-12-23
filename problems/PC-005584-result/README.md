# PC-5584 · A uniform Slater bound for disjoint log-concave products with arbitrary fractional masses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Particle-number-independent semiclassical upper bound on canonical kinetic energy functionals in dimensions at least two](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5584)

**Partial result**. The single-determinant question for a density class with no bound on the number, relative scales, masses, or separation of components. Each component is a rotated product of one-dimensional log-concave probabilities with peak heights within a factor two of each other, times its mass. Their interiors are disjoint. Only the total mass must be integral.

For this class the requested inequality holds with $`B_{d,q,\varepsilon}`$ independent of the density and particle count. I also give a sufficient compactness condition in mass coordinates. The determinant can have coherent matrix elements between different components even though its spatial diagonal has exactly the specified pieces.

Assume each component has square root in $`H^1`$ after zero extension. The general Slater question remains open. The factor two can be any fixed aspect bound at the cost of a constant depending on it.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
