# PC-3658 · A dual-unitary free-transport construction for prescribed Potts current correlations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3658) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Partial / conditional result.** A translation-invariant dual-unitary circuit built from the three-state ($`\mathbb{Z}_3`$) analogue of the fermionic SWAP gate ($`U|m,n\rangle = \omega^{mn}|n,m\rangle`$) acts on the parafermion string operators $`F_j^+(q), F_j^-(q)`$ as exact one-site chiral translation, realizing free chiral transport of parafermion modes with nontrivial $`\mathbb{Z}_3`$ exchange statistics on the measured sector. Paired with a positive finite-block reference state encoding prescribed equal-time chiral Wightman data, it reproduces separated, non-null, ordered real-time correlations of neutral diagonal currents carrying those exchange phases—in particular, when the input data are chosen to be the diagonal $`(2/3,2/3)`$ parafermion currents of the $c = 4/5$ three-state Potts CFT, including their non-real timelike exchange phase $\omega$.

**Scope and limitations.** This is a partial result, not a full solution to PC-3658. The CFT correlators, scaling dimension $4/3$, and central charge $c=4/5$ are prescribed as input by the reference state rather than dynamically identified from the scaling limit; the identical construction reproduces any smooth neutral chiral data obeying the same $`\mathbb{Z}_3`$ exchange phases, including non-conformal data. On the measured sector the gate is not genuinely interacting: it realizes free chiral transport of parafermion modes, and the nonzero timelike commutator reflects exchange statistics rather than interaction. The field normalization grows rapidly, and we claim neither contact-term convergence, full CFT spectrum recovery, nor emergence from simple initial states.

## Reproduction

Run `python3 -I -W error check.py` (or `python3 -O check.py`) in this directory with Python 3.10 or later. Only the standard library is needed. The checks verify specific finite algebraic steps and error scales and do not verify the entire analytical argument.

## Sources

None found for this problem in earlier submissions. The search also returned PC-4582 on a different spectral problem.

- B. Bertini, P. W. Claeys, and T. Prosen, *Exactly solvable many-body dynamics from space-time duality*, [arXiv:2505.11489](https://arxiv.org/abs/2505.11489).
- A. B. Zamolodchikov and V. A. Fateev, *Nonlocal (parafermion) currents in two-dimensional conformal quantum field theory and self-dual critical points in $`\mathbb{Z}_N`$-symmetric statistical systems*, JETP 62 (2), 215 (1985), [JETP PDF](https://www.jetp.ras.ru/cgi-bin/dn/e_062_02_0215.pdf).
- R. S. K. Mong, D. J. Clarke, J. Alicea, N. H. Lindner, and P. Fendley, *Parafermionic conformal field theory on the lattice*, [arXiv:1406.0846](https://arxiv.org/abs/1406.0846).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
