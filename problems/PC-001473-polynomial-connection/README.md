# PC-1473 · Gauging polynomial shifts and local frames with a finite polynomial multiplet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1473) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Partial result (Higgs/Stueckelberg phase on curved, torsionful frames).** A semidirect-product spatial affine connection $A=(\omega,b)$, an affine origin $X$, a $V$-valued gauge 1-form $B$, and a polynomial Stueckelberg multiplet $\Theta\in V$ gauge any finite-dimensional translation- and $K$-closed polynomial multipole algebra together with local spatial frames on arbitrary curved, torsionful Aristotelian manifolds. Subtracting $\mathcal{R}\Theta$ in $H = DB - \mathcal{R}\Theta = -DU$ cancels both rotational curvature and spatial torsion, placing the curved-space gauge sector in a Higgs/Stueckelberg phase (unitary gauge $\Theta=0$ leaves a massive $V$-valued 1-form), generalizing the charge-dipole Stueckelberg/Higgs constructions of `arXiv:2107.13884` and `arXiv:2111.03973` to arbitrary polynomial spaces $V$ with an affine-origin coframe. We also construct $\Theta$-independent couplings for a generic charged matter field $\phi$ on curved, torsionful backgrounds and work out explicit flat-limit reductions for both charge-dipole and quadrupole symmetries.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10+ and NumPy installed. Output is recorded in [check_output.txt](check_output.txt).

## Sources

- [Towards classification of Fracton phases: the multipole algebra](https://arxiv.org/abs/1812.05104) (A. Gromov)
- [Fractons, symmetric gauge fields and geometry](https://arxiv.org/abs/2107.13884) (F. Peña-Benítez, Introduction & Sec. III)
- [Fractons in curved space](https://arxiv.org/abs/2111.03973) (A. Jain & K. Jensen, Sec. 3, Eqs. 3.32–3.33, & Sec. 5)
- [Fracton Gauge Theories in Curved Spacetimes](https://arxiv.org/abs/2503.08621) (E. Afxonidis, A. Caddeo, C. Hoyos & D. Musso)

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
