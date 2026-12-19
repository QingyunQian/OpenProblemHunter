# PC-1472 · Testing the full local algebra against periodic multipole shifts on commuting lattice representatives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1472) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Partial result.** On a chosen finite-torus commuting prime-clock or Pauli lattice representative, pairing periodic exponentiated multipole shifts with the full compressed local algebra $U_r$ (including symmetry-breaking local operators) yields the symplectic rank formula $k_{\mathrm{invisible}}(r) = (\dim L - u - z)/2$ separating invisible quantum logical pairs from locally readable classical sector labels. Explicit binary ($p=2$) and odd-prime ($p=3$) calculations on 2D triangular single-check clock models at $L = p^m - 1$ show that $L-1$ independent fractal multipole shifts survive torus periodicity yet $u = z = L-1$ and $k_{\mathrm{invisible}}(1) = 0$, demonstrating concretely why shift periodicity or excitation polynomials alone cannot diagnose intrinsic topological order.

**Scope, literature comparison, and open gap.** This is a **partial result**, not a full solution to PC-1472. The argument operates on a chosen commuting clock or Pauli lattice representative and **assumes rather than constructs a uniformly gapped local path** from the Higgsed multipole effective theory to that representative, leaving the field-theoretic link open. Moreover, the finite-strength perturbative stability certificate ($U_r = 0$ plus local stabilizer generation) is the known **TQO-1 / TQO-2** condition of Bravyi, Hastings, and Michalakis ([arXiv:1001.0344](https://arxiv.org/abs/1001.0344)), equivalently **Haah's exactness criterion** $\ker \epsilon = \mathrm{im}\,\sigma$ for translation-invariant Pauli codes ([arXiv:1204.1063](https://arxiv.org/abs/1204.1063)), which already settles the 3D cubic code (included here only as a self-contained benchmark).

## Reproduction

Run `python3 -I -W error check.py` (or `python3 -O check.py`) in this directory with Python 3.10 or later. Only the standard library is needed. The checks verify finite-torus periodic shift counts, the symplectic rank identity $k_{\mathrm{invisible}}(1) = 0$ on triangular clock tori, ternary transfer periodicity, and finite cubic-code logical counts.

## Sources

None found for this problem in earlier submissions.

- A. Gromov, *Towards classification of Fracton phases: the multipole algebra*, [arXiv:1812.05104](https://arxiv.org/abs/1812.05104).
- J. Haah, *Commuting Pauli Hamiltonians as maps between free modules*, [arXiv:1204.1063](https://arxiv.org/abs/1204.1063).
- S. Bravyi, M. Hastings, and S. Michalakis, *Topological quantum order: stability under local perturbations*, [arXiv:1001.0344](https://arxiv.org/abs/1001.0344).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
