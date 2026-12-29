# PC-6979 · Fixed second momentum away from Gamma, with direct nonlinear supercell tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6979) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9974#issuecomment-8158844519) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4b5aaec22b42da40b29dc1308b5484e8ae0d462f/problems/PC-006979)

**Partial result.** At the fixed second leg 2π(3,2,5)/17 the new 13³ direct grid and the independent nonlinear targets at M=1025 give absolute errors 0.01340, 0.00368, 0.00890 along 001, 101, 111 for the phased dipole alone. With the first-leg derivative all three are below 0.00008.

Fixed second-phonon momentum away from Γ and direct coarse samples at that same momentum. The joint small-momentum problem remains open.

## Revision

Added the generic supercell comparison requested by the reviewer and excluded the nonuniform small-q regime.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and NumPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B direct.py
python3 -B generic.py
python3 -B verify.py
```

[Output](verification_output.txt). The first table compares to independently iterated nonlinear polarization for four directions and three periods. Subsequent checks cover the earlier analytical tests.

## Sources

[Dipole theory](https://arxiv.org/abs/2412.09470), [mobility example](https://arxiv.org/abs/2603.10954), [quadratic interpolation](https://arxiv.org/abs/2609.17433).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9974#issuecomment-8115957496) identified the position phase in [Eqs. (59) and (61)](https://arxiv.org/pdf/2412.09470), supplied the generic momentum and diagnosed the missing derivative.
