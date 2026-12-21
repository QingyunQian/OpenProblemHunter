# At least 162 Pauli settings for four-body coverage on 100 qubits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

We obtain $\mathrm{CAN}(4,100,3)\ge162$. At 161 rows every column has symbol counts $51+x,51+y,51+z$ with $x+y+z=8$. Two test vectors formed by summing rows in symbol classes force the projector trace to be at least $793400/4909>161$.

Qingyun Qian proposed [#3721](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721). Its pair-cell and global Gram arguments gave 159. We recover the cell constraint and instead bound the trace of each two-dimensional diagonal block of the row-space projector, taking account of its own marginal counts.

The result concerns the lower endpoint only. It does not determine the minimum, improve the upper schedule or address the asymptotic constants. Two implementations check the finite inequalities using exact rationals.

## Proof and verification

See [the derivation](proof.md) and [work log](log.md). The following checks use Python.

    python3 -B verify.py
    python3 -B independent.py

## Sources

- [Problem and prior bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721)
- [Hansenne et al., Optimal Overlapping Tomography](https://arxiv.org/abs/2408.05730)

Text and data are licensed under CC BY 4.0. Code is licensed under Apache-2.0.
