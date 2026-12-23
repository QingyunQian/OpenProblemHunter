# PC-90622 · Nonthermal HMF propagation up to every time exponent below one third

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90622) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the exact initial distribution and dynamics in the question we prove the stated bounded-Lipschitz convergence on |t|≤N^a for every fixed a<1/3. This includes a=1/4 and goes beyond the N^(1/8) result discussed in #5004. It does not reach N^(1/2).

The search found the proposal #5004 and no earlier solution issue. Caglioti and Rousset provide the cited starting point. Here a finite time-ordered expansion and interval Fourier bounds retain oscillatory cancellation at every fixed depth. See the [background abstract](https://www.math.unipd.it/~marson/IPERPD/Caglioti.pdf).

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See [#5004](https://github.com/OpenRSI-Foundation/physics-commons/issues/5004)  for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
