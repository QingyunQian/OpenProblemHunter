# PC-8813 · A nonunit empty-mode Schur determinant on a three-orbital fermionic return path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can the empty-mode determinant be removed from the fermionic semiclassical propagator?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8813)

**Full solution**. Counterexample using the real classical Hamiltonian in Eq. (23) of Engl et al., with the endpoint blocks of Eqs. (65)–(68).

For the interacting return $`101\to101`$ at $`T=\pi/2`$ the occupied block is $`C=1`$ but $`|\det(A-BC^{-1}D)|^2=1+\pi^4/64`$. Its contribution to the diagonal weight is $`(1+\pi^4/64)^{-1/2}`$. The modulus is invariant under empty-orbital rephasing.

This evaluates the specified semiclassical expression. It makes no claim of quantitative accuracy of stationary phase for a small exact quantum system.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
