# PC-1473 · Gauging polynomial shifts and local frames with a finite polynomial multiplet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1473) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

A semidirect-product connection, an affine origin and polynomial phase fields gauge a finite multipole algebra together with the spatial frame. Subtracting curvature acting on the phase cancels the entire gauge variation including translation torsion. Flat residual shifts are exactly the required polynomials.

The target is the Lie algebra. The construction allows extra fields, does not impose a compact lattice on higher coefficients and does not require an unbroken massless gauge sector.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem.

[Multipole algebra](https://arxiv.org/abs/1812.05104), [dipoles on curved backgrounds](https://arxiv.org/abs/2107.13884), [vector formulation](https://arxiv.org/abs/2503.08621).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
