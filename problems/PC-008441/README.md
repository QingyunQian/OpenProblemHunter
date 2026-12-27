# PC-8441 · Seventh-harmonic discrimination of rigid nodal rings with interband transitions and relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8441) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a periodic two-band model with fixed loop shapes and orientations the linked and unlinked benchmarks have seventh/fundamental current ratios 0.000755 and 0.0000876 at unit excursion. The response stays continuous at contact.

The proposed fixed-shape comparison beyond ballistic transport. Solve the full orbital density matrix with relaxation, group and interband currents and no expansion in field. The pair of calibrated structures is discriminable despite a higher-field reversal of the fifth-harmonic ordering.

## Reproduction

Run `python3 verify.py` with NumPy and one CPU thread. [Reference amplitudes and controls](trace/check.txt) list orders 1,3,5,7,9 and maximum drift between cycles.

Full answer for the controlled two-loop model route. This is a dispersive lattice model, not a compound-specific measurement. The indication is a finite-separation contrast, without invariance under changing the band velocities or a uniform margin near touching.

## Sources

[Tai and Lee](https://arxiv.org/abs/2006.16851), [linked-loop HHG](https://doi.org/10.1103/PhysRevB.102.035138), [glide selection](https://arxiv.org/abs/2508.16494).
