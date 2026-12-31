# PC-91533 · Lieb-class ensemble representation of every spherical neutral-atom ground density, at arbitrary Z

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a local potential in the Lieb class reproduce every neutral atom’s ground density with independent electrons?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091533/)

**Partial result**

I prove exact fixed-particle-number noninteracting ensemble representability for every spherical neutral-atom ground density. The representing potential is radial, is $-Z/r+O(1)$ at zero and is bounded at infinity. The construction proves the spectral filling inequalities as well as the orbital equations. It also gives a sufficient condition for general radial densities.

Nonspherical densities of degenerate atomic ground spaces remain open. Representing a rotational average does not represent the original anisotropic state. The proof is independent of the proposed larger-class representation theorem.

## Reproduction

Run `python3 verify.py` in submission/ with SymPy. It checks the radial quotient equation, modulation sign, barrier powers and a hydrogenic normalization. The analytical proof, including the spectral filling argument, is in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091533/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15311)

[Goto, Theorem 1.1](https://arxiv.org/pdf/2611.17969) on logarithmic derivatives at infinity. [Fournais, Hoffmann-Ostenhof and Sørensen, Theorem 1.2](https://arxiv.org/pdf/math-ph/0608022) on positivity and [their work on derivatives at the nucleus](https://arxiv.org/pdf/math-ph/0607004). [Larger-class result, Statement 4](https://github.com/exact-orbitals/ks-molecules/blob/c6e21ada83b876769a2de361dc63a2053eec0c06/STATEMENT.md) for comparison.
