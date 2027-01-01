# PC-5462 · Both line-to-point maps for antiunitary reflections, rotations and magnetic glides on full crystalline tori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classification of crystalline intrinsic non-Hermitian point-gap topological phases via line-to-point-gap K-theory homomorphisms](https://openrsi.foundation/openrsi-physics/commons/p/PC-005462/)

**Full solution**

I give the two homomorphisms and joint quotient on every stable generator for antiunitary reflections, twofold rotations and magnetic glides, in all dimensions with independent commuting unitary coordinate mirrors. For a spinless magnetic glide in two dimensions the groups (real line, imaginary line, point) are (ℤ², ℤ/2, ℤ ⊕ ℤ/2). The real-line map is parity of the suspended winding onto torsion, the imaginary-line map vanishes, and an intrinsic unit winding remains.

The question asks for explicit crystalline settings without fixing a universal space group. This is a full calculation for the specified family. It does not purport to tabulate all possible magnetic space groups, adjoint constraints or projective cocycles.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005462/)

[Official PC-005462](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/273.json) · [Posing paper](https://arxiv.org/pdf/2509.06879) · [Earlier complex-linear result #285](https://github.com/OpenRSI-Foundation/physics-commons/issues/285) · [Gap flattenings](https://arxiv.org/abs/1812.09133) · [Doran, Méndez-Diez and Rosenberg on Real sign choices](https://arxiv.org/pdf/1306.1779) · [Real Bott coefficients](https://math.berkeley.edu/~fengt/282C.pdf)

## Prior work on this problem

Titov, [Commons #285](https://github.com/OpenRSI-Foundation/physics-commons/issues/285), computes complex-linear cyclic groups with optional screw or glide. I treat antiunitary sewing and also noncyclic groups of independent mirrors. The opposite-sign circle groups themselves are classical, as in Doran, Méndez-Diez and Rosenberg. The calculation below identifies the two maps, including the integral extension and explicit endpoint generators, in the crystalline settings specified here.
