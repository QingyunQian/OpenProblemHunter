# PC-90614 · The microscopic Hubbard collision slope up to inverse coupling divided by two logarithms

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The nonlinear fermionic Boltzmann limit of the weakly interacting three-dimensional Hubbard model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90614)

**Partial result**. A growing-time asymptotic of the actual unitary dynamics, after the thermodynamic limit, for all the initial profiles in the question. It identifies the first nonlinear change but does not reach a fixed positive kinetic time.

For any continuous momentum test, the occupation change divided by $`\lambda^2 t`$ tends to the pairing with $`C(f_0)`$ whenever $`t\to\infty`$ and $`t\le |\lambda|^{-1}\log^{-2}(1/|\lambda|)`$. All higher orders are controlled on this window.

The scaled times still tend to zero. The argument does not justify iterating with a quasifree restart on the kinetic scale.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
