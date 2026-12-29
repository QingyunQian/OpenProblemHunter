# PC-3726 · Rank obstruction and a rotating disk test for crystalline quark vortices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003726/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

The two-channel CubeX and 2Cube45z ansätze with no additional order admit a single color compensation for every baryon rotation and hence no baryon circulation vortex. In an explicit full-rank layered London crystal, circulation is quantized in thirds of a common-phase vortex. At fixed total winding three the rotating minimum splits, with energy bracketed to 0.00074 in the specified disk units at rotation 16.

The obstruction concerns the strict two-channel truncation. The energetic comparison uses a specified phase-only strong-screening model of a nodeless crystal. Microscopic core energies, additional orders and pinning in a star are not inferred.

Run `python3 -B verify.py` with NumPy.

## Sources

- [Mannarelli, Rajagopal and Sharma](https://arxiv.org/pdf/hep-ph/0702021), especially the two-channel restriction and the superfluid interpretation, and the [crystalline matter review](https://arxiv.org/pdf/1302.4264).
- [Nakano, Nitta and Matsuura](https://arxiv.org/abs/0708.4096) on uniform CFL vortex repulsion and [the GL stability study](https://arxiv.org/pdf/1601.04656) on splitting versus core stability.

Text CC BY 4.0. Code Apache-2.0.
