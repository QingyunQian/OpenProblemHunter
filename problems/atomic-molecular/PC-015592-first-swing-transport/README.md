# PC-15592 · Finite-entropy first-swing instability of a condensate in a translating trap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015592/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

A sudden moving trap reaches the instability on its first momentum swing. An isentropic unit-filling current law gives the threshold as a secant of the flow energy. With one fitted entropy the seven critical speeds have RMS residual 4.12 µm/s and leave-one-out RMS 4.93 µm/s. The implied mean horizontal displacement is 3.49 recoil energies without fitting a depth shift. The linear zero is 11.02. Neither the launch nor the reduced current alone gives this agreement.

A quantitative mechanism with testable ramp and entropy predictions. The fitted effective entropy was not independently measured. The assumptions include a unit-filling bottleneck, rigid motion to first onset and local equilibrium. The calculation does not establish a unique cause or a shifted equilibrium Mott point.

Run `python3 -B verify.py` with NumPy and SciPy on a single BLAS thread.

## Sources

- [Reichsöllner et al., Quantum Engineering of a Low-Entropy Gas of Heteronuclear Bosonic Molecules in an Optical Lattice](https://arxiv.org/pdf/1607.06536), Fig. 4 and supplementary sections on experimental timing and critical transport velocity.
- [Altman et al., Superfluid-Insulator Transition in a Moving System of Interacting Bosons](https://arxiv.org/pdf/cond-mat/0411047), mean-field current instability.
- [Mun et al.](https://arxiv.org/pdf/0706.3946), comparison with imposed motion of the lattice.

Text CC BY 4.0. Code Apache-2.0.
