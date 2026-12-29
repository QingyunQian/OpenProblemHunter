# PC-10440 · A compact-release bound and four-channel hypertriton yields in a diluting gas

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010440/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

For compact release into a finite-range halo Hamiltonian I bound conversion by the interior halo norm and the integrated spectral width of the medium interaction. With 2.2 fm support and the specified 50 MeV fm/c pulse, the collision-free ceilings are 0.268, 0.337 and 0.422 at separation energies 0.1, 0.2 and 0.4 MeV. The explicit release and loss calculation gives 10.3%, 14.0% and 18.9% final yields from the initial population.

Conditional negative result for protected compact precursors with limited coherent driving, irreversible loss and no external regeneration. The mean excitation constraint is imposed on the wave packet. This is not an extraction of the actual hadron-gas potential.

Run `python3 -B verify.py` with NumPy and SciPy.

## Sources

- [The Hypertriton Puzzle, Sec. IV](https://arxiv.org/pdf/2410.05569)
- [Three-body halo calculations](https://arxiv.org/abs/nucl-th/9608026)
- [Comparative study of production scenarios](https://arxiv.org/abs/2611.02958)

Text CC BY 4.0. Code Apache-2.0.
