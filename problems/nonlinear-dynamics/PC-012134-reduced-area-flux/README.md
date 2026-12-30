# PC-12134 · A reduced-area and flux reduction with hyperbolic orbits

**Partial result.** The quotient data still contain the family of reduced heights h. A comparison requires finding the quotient diffeomorphism b and the reparametrization g simultaneously. The area and phase obstructions test reconstruction once those data are supplied. I do not extract invariants deciding this remaining equivalence or give realization conditions for an independent family of glued Reeb graphs.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012134/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A quotient reduction and a conditional reconstruction test for the class in PC-12134. The inputs are three-dimensional quotient data, circle transition phases, reduced areas, one scalar height and an abelian class of one-forms. The differential realization obstruction is a scalar integral on each slice, including punctured critical slices. The height comparison uses the same base change on all sheets.

The invariants can be infinite-dimensional. A proposed comparison can be tested using fixed linear and normal-bundle models, maps in three dimensions and abelian equations. Run `python3 -B verify.py` with SymPy for independent local checks.

## Sources and scope

- [Bolsinov, Matveev, Miranda and Tabachnikov](https://arxiv.org/abs/1804.03737) give the open-problem background. [Efstathiou, Hohloch and Santos](https://arxiv.org/abs/2411.17509) develop an affine invariant in a related class.
- [Lerman, Meinrenken, Tolman and Woodward](https://arxiv.org/abs/dg-ga/9603015) give the proper-momentum connectedness input. [Karshon](https://arxiv.org/abs/dg-ga/9510004) classifies compact Hamiltonian circle spaces, without the second Hamiltonian.
- [Earlier PC-14442 solution](https://github.com/QingyunQian/OpenProblemHunter/tree/16d6b699787a164fb1966fa9f5d8ab9cab1b4386/problems/mathematical-physics/PC-014442-complexity-one) used local quotient atlases and sheaf descent for leaf equivalence. Here the four-dimensional realization obstruction is evaluated by integrals on reductions, the residual class is explicit in relative forms, and global numerical linkage of disconnected components is imposed.

Text and data CC BY 4.0. Code Apache-2.0.
