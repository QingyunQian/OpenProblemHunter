# [PC-4147 · Finiteness of single-coordinate displacement kurtosis at the infinite-dimensional dynamical glass transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-004147/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Critical tracer moments from the fixed-lag mean-field law and a uniform billiard bound

**Claim** · full solution

In the equilibrium infinite-dimensional mean-field theory, every fixed even coordinate moment is finite at each fixed scaled lag and on the critical plateau. The moment of order 2m is (2m−1)!! times the m-th power of the scaled MSD. The limiting kurtosis is 3 and the critical fourth moment is about 15.96287. An exact isotropy and speed estimate excludes hidden rare-path contributions to these limits. I also give a spectral bound, prove uniqueness of the finite critical cage-size fold and test the predictions on 98,304 Poisson billiard paths up to d = 128.

This solves the question in the standard physical DMFT description. The finite-lag bounds, moment transfer and speed conversion are rigorous. The fixed-lag weak DMFT law and approach to the caging plateau are physical inputs. I do not prove the microscopic hard-billiard DMFT limit from first principles. The order is dimension first, then lag. The rescaled susceptibility may still diverge. The numerical tests include fit sensitivity and an independent static-shell sampler.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Full regeneration also uses GCC 13.3 with libstdc++ and Bash. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Biroli et al., Local dynamical heterogeneity in glass formers](https://arxiv.org/abs/2109.11822), question following (8).
- [Biroli et al., Mean-field caging in a random Lorentz gas](https://arxiv.org/abs/2102.12019), (47)–(50), (55)–(57) and inertial extension.
- [Liu et al.](https://arxiv.org/abs/2108.02378), Newtonian single-coordinate dynamics.
- [Biroli et al., Interplay between percolation and glassiness in the random Lorentz gas](https://arxiv.org/abs/2003.11179), (1), (B11) and the critical caging solution.
- [Manacorda et al.](https://arxiv.org/abs/2002.09216), memory plateau in the Newtonian hard-sphere theory.
- [Charbonneau, Hu and Morse](https://arxiv.org/abs/2312.07643), Secs. I and II.

Text and data CC BY 4.0. Code Apache-2.0.
