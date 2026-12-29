# PC-13853 · Particle-resolved stress release and startup overshoot after cyclic training

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013853/)

In 144 independently prepared 3D Hertzian glasses with balanced conditioning and training phases, the ensemble startup direction gap falls below 1% RMS of peak by the first measured training cycle. From cycles 1 to 32, contact changes with nonaffine displacement of at least 0.06 mean diameters constitute 2.81% of particle-steps and contribute −1.521 × 10⁻⁶ to a variance change of −1.931 × 10⁻⁶. The 49.65% of labels experiencing such events contribute +0.305 × 10⁻³ to the +0.304 × 10⁻³ increase in startup peak above the extended flow reference.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 -IB verify.py` with NumPy, g++ and a temporary directory with about 250 MB free. Use a single CPU thread. A full run takes roughly 10–15 minutes on the reference CPU with load-dependent variation. Tested with g++ 13.3 and NumPy 2.2.6. To keep and audit all raw text files separately, run

```sh
g++ -O3 -std=c++17 -ffp-contract=off condition.cpp -o glass
./glass 144 .005 32 1600 con.cycle con.late > con.box
python3 -IB verify.py con.box con.cycle con.late
```

The arguments are the box count, training amplitude, training cycles, steps per cycle, per-cycle path and extended startup path. A dash for the per-cycle path with an extended path runs the extended readouts alone. Omitting the final path runs the short tests and cycle tracking alone. The two passes use the same seeds. The verifier checks the linked particle stresses at rest and at strain 0.3072 exactly. The source files generate all data without downloads.

- `con.box` has box, cycle, particle, local stress, nonaffine displacement and contact symmetric-difference count since the last sampled state, strain half-range, cell shear, recovery strain change, preshear flow, then 48 sign-adjusted startup stresses per direction.
- `con.cycle` has box, cycle, particle, recovered stress, displacement and changed contacts since the preceding cycle, additional hold strain drift, additional hold macroscopic stress, first hold strain change, and additional hold particle stress.
- `con.late` has box, cycle, sign, particle, recovered stress, sign-adjusted stress at 0.3072 and three sign-adjusted block averages. The first two files use 0 for the pre-conditioning baseline. Differences involving that baseline are excluded from the aging accounting.

Reference SHA-256 values, which may be platform dependent, are

```text
7fcc1e12efd11a63b0c914146b38b029221a1681b33e2d84eddd92bc77fbd521  con.box
6a2e85faee04b7f29a022ded0753755e755320817d0f6f33266492485d646c8d  con.cycle
2e063e91178da77d62a15521b3ecf1e0e351a834231123f64c52320e93a60d2d  con.late
```

Optional negative control omitting the conditioning step

```sh
g++ -O3 -std=c++17 -ffp-contract=off age.cpp -o control
./control 144 .005 32 1600 control.cycle > control.box
python3 -IB verify.py control.box control.cycle
```

## References

- Edera et al., [Mechanical Tuning of Residual Stress, Memory, and Aging in Soft Glassy Materials](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.15.011043), Phys. Rev. X 15, 011043 (2025), [journal record](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.15.011043), [preprint](https://arxiv.org/abs/2402.08293).
- Chen et al., [Microstructural and rheological training and memory of nanocolloidal soft glasses under cyclic shear](https://arxiv.org/abs/2312.17696), Phys. Rev. Materials 9, 025601 (2025).

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
