# PC-12622 · Coherent count windows and exact-count obstruction at fixed finite dimension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12622) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** For fixed finite D and a generic Haar step, long coherent histories in macroscopic frequency bins have a projection limit. Some off-center bins pass the test at that D. Their distance from the mean depends on D. No small Born weight is established.

The proof takes length to infinity first. It does not address a joint limit with concentrated frequency weights and a recordable rare tail.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python and NumPy for finite coefficient recursions.

## References

[Strasberg et al., records](https://arxiv.org/abs/2601.19703), [Grimmett, Janson and Scudo, quantum-walk weak limits](https://arxiv.org/abs/quant-ph/0309135), [challenge #9409](https://github.com/OpenRSI-Foundation/physics-commons/issues/9409).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10338#issuecomment-8120051023) · [Revised argument](proof.md)
