# PC-2875 · Prescribed transverse Hopf partners for arbitrary linear circle symmetry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hopf-link partner for a prescribed Reeb orbit with rotation number greater than one](https://openrsi.foundation/openrsi-physics/commons/p/PC-002875/)

**Partial result**

The answer is affirmative for every positive multiple of the standard form invariant under $(z_1,z_2)\mapsto (e^{2\pi iat}z_1,e^{2\pi ibt}z_2)$ for a primitive integer pair $(a,b)$. The partner can always be chosen to be a symmetry orbit or fixed circle. I prove transverse link isotopy for the specified component, including at $1+1/k$, without dynamical convexity, nondegeneracy or a global section assumption.

No assertion for arbitrary nonsymmetric forms. The proof also gives persistence for nearby specified orbits when the constructed partner has nonzero local return index.

## Reproduction

Run `python3 verify.py` in submission/ with the standard library to audit the sign and slope tests in finite ranges. See [solution.md](submission/solution.md) for the general proof.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002875/)

[Hryniewicz and Salomão, §6 including Theorem 6.4 and the qualification following it](https://arxiv.org/pdf/1712.01925), [Hopf-link question, Remarks 1.2–1.3](https://arxiv.org/pdf/2512.08190) and [global sections](https://arxiv.org/abs/1912.01078) give context. The only satellite estimate needed is [Schubert’s genus inequality in the form recalled at (2)](https://arxiv.org/pdf/1806.11151).
