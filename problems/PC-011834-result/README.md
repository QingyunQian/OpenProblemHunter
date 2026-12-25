# PC-11834 · The six-point reconstruction defect is a triple-product variance under lower-order controls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Six-point reconstruction from ETH free cumulants in the integrable XXZ chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11834)

**Partial result**. A finite-size reduction of the XXZ test to diagonal observables of length at most three and an entry participation sum, plus a sufficient condition in the infinite chain.

In a real energy basis let $`B=A(t)`$. Up to a dimension-independent error bounded by the rms diagonal fluctuations for one and two insertions and the square root of the normalized fourth-power entry sum, the exact trace minus the proposed reconstruction equals three times the diagonal variance of $`ABA`$. Thus when the lower tests decay, the missing condition is both necessary and sufficient. Ergodicity in time of the infinite bulk trace state would suffice for all tests.

I do not prove the needed concentration or time ergodicity at anisotropy 0.55. The reduction isolates a falsifiable positive obstruction even if the lower tests pass. No limit is inferred from short chains.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
