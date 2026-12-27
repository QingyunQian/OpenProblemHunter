# PC-91034 · Strict site-tuning gain for every finite chain by a symmetric-root displacement

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91034) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For every n >= 2 the free loss is strictly below the aligned loss. At any aligned optimum, shifting a symmetric pair of reflection roots infinitesimally to lower energy gives an explicit improving direction. A finite quantitative gain bound follows.

Proves strictness at every finite size, with no numerical optimization of the chain. The Fermi-weight divided-difference sign is certified by polynomial inequalities with a Taylor remainder.

## Reproduction

Run `python3 verify.py` using the standard library. [Exact-test outputs](trace/check.txt) display rounded bounds after the integer operations.

Partial. Strict finite-size gain does not decide whether the gain has a positive finite n^-5 coefficient.

## Sources

[Zhang and Cui, proposal #9216](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216), [polynomial reduction, ``3–4](https://github.com/DelicateNorman/aligned-dot-thermoelectric/blob/316a523bb9822cc161f0112658dea8905b44fd32/proof.pdf), [quantum dot filters](https://arxiv.org/abs/2103.04322).
