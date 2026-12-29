# PC-15156 · A joint parametrization of the cuprate relaxation dip, low-temperature turnover and momentum sorting

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15156) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9892#issuecomment-8159485983) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/755fb29a02d23375a0342b71bd34034a55d46a39/problems/PC-015156)

**Partial result.** In the revised two-component example, both slow scales at 65 K fall below one third of their values at 75 K and 55 K. They fall again on cooling below 45 K. The sorting reversals are bracketed near 65.51 and 147.23 K.

A phenomenological consistency test and cross-control prediction. This is not an experimental fit or an identification of the microscopic mediator.

## Revision

Changed all three ingredients identified in review and made the imposed trends and the remaining experimental test explicit.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B temperature.py
```

[Output](verification_output.txt). Columns are temperature, narrow and broad slow times, pinning fraction, and two level times in seconds.

## Sources

[YBCO XPCS](https://doi.org/10.1073/pnas.2412182121), [LSCO XPCS and comparison](https://journals.aps.org/prb/abstract/10.1103/9sg4-52qz).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9892#issuecomment-8114784917) identified the sign, cooling trend and line-shape constraints and credited [Porter et al., Fig. 3 and model](https://doi.org/10.1073/pnas.2412182121).
